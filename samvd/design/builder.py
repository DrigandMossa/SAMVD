"""Assemble a Design from a Config: run the gate, cut the antigen window, lay out the
cassette on the arm's backbone, run the checks.

The antigen arms do something the augmentation designers this is built from never had to:
they carry a FRAGMENT of the patient's protein, not the protein.  So the insert is cut from
the supplied coding sequence at the payload's window, and for a deliberately dead tolerogen
the active-site codon is substituted here, in the emitted sequence, where it can be read and
checked - rather than left as an instruction in a note for someone to apply by hand.
"""

import re
from typing import List, Optional, Tuple

from ..model import Config, Design, Feature, Gate
from ..parts.elements import (BACKBONES, BUILT_IN_IDS, CAPSIDS, CD3Z_LEN, COSTIM, CPPT_LEN,
                              DETARGET, FC_LEN, HINGES, IMMUNE_DETARGET, ITR_LEN, KOZAK_SEQ,
                              LINKER_LEN, LIVER_DETARGET, LIVER_PROMOTERS, LTR3_LEN,
                              LTR5_LEN, MARKERS, MUSCLE_PROMOTERS, P2A_SEQ, POLYA,
                              PROMOTERS, PSI_LEN, RRE_LEN, SIGNAL_PEPTIDES, STOP_SEQ,
                              WPRE_LEN, WPRE_SHORT_LEN)
from ..parts.payloads import PAYLOADS, TARGET, epitope_window
from ..parts.programs import PROGRAMS
from ..patient.gate import run_gate
from ..patient.parse import select_cds
from ..patient.variants import input_gene
from ..seqops import clean_sequence, pick, translate
from .checks import check_insert

DEAD_SITE_CODON = "GCT"          # alanine


def resolve_parts(cfg: Config):
    """Validate and resolve every catalogue choice.

    Shared by the build path and the --gate path, so that a dry run rejects everything the
    real run would reject.  A dry run that passes where the build fails is worse than none.
    """
    program = pick(cfg.program, PROGRAMS, "program")
    P = PROGRAMS[program]
    payload = pick(cfg.payload or P["default"], PAYLOADS, "payload")
    if PAYLOADS[payload]["arm"] != program:
        raise ValueError("Payload %s belongs to the %s arm, not %s. Payloads for %s: %s"
                         % (payload, PAYLOADS[payload]["arm"], program, program,
                            ", ".join(P["payloads"])))
    backbone = PAYLOADS[payload]["vector"]
    capsid = pick(cfg.capsid or P["capsid"], CAPSIDS, "capsid or envelope")
    if CAPSIDS[capsid]["backbone"] != backbone:
        fits = [k for k, v in CAPSIDS.items() if v["backbone"] == backbone]
        raise ValueError("%s is a %s capsid/envelope and the %s arm is %s. Choose from: %s"
                         % (capsid, CAPSIDS[capsid]["backbone"], program,
                            BACKBONES[backbone]["name"], ", ".join(fits)))
    prom = pick(cfg.promoter or P["promoter"], PROMOTERS, "promoter")
    polya = pick(cfg.polya or ("synthetic" if backbone == "aav" else "none"), POLYA,
                 "polyadenylation signal")
    detarget = [pick(d, DETARGET, "detargeting cassette") for d in cfg.detarget]
    marker = pick(cfg.marker, MARKERS, "marker")
    hinge = pick(cfg.hinge, HINGES, "hinge")
    costim = pick(cfg.costim, COSTIM, "costimulatory domain")
    route = pick(cfg.route or P["route"], ["in-vivo", "ex-vivo"], "route")
    return program, payload, backbone, capsid, prom, polya, detarget, marker, hinge, costim, route


def cut_window(cds: str, window: Optional[Tuple[int, int]]) -> Tuple[str, str]:
    """Cut the coding sequence for a residue window.  Returns (slice, note).

    The window is in residue numbers on the full-length protein, so the cut is at
    (lo-1)*3 to hi*3.  A supplied sequence shorter than the window is not silently
    truncated: a short cut would be a different antigen from the one the design names.
    """
    if not window:
        return cds, ""
    lo, hi = window
    start, end = (lo - 1) * 3, hi * 3
    if len(cds) < end:
        raise ValueError(
            "The supplied %s coding sequence is %d bp, too short for the payload's window "
            "(residues %d-%d needs %d bp). Cutting it short would build a different antigen "
            "from the one the design names. Check that the whole CDS was supplied and that "
            "it is the right transcript." % (TARGET["gene"], len(cds), lo, hi, end))
    # The protein length excludes the terminator: counting the stop codon as a residue
    # would report a 888-residue protein as 889 in the feature label that records exactly
    # which part of it went in.
    residues = len(cds) // 3
    if cds[-3:].upper() in ("TAA", "TAG", "TGA"):
        residues -= 1
    return cds[start:end], "residues %d-%d of %d" % (lo, hi, residues)


def kill_active_site(seq: str, window: Tuple[int, int]) -> Tuple[str, List[Tuple[str, str]]]:
    """Substitute alanine at the active-site residues that fall inside the window.

    Done to the sequence rather than described in a note, so the inactivation is in the
    GenBank file that goes to synthesis and can be checked by translating it.
    """
    msgs: List[Tuple[str, str]] = []
    lo, hi = window
    changed = []
    out = seq
    for pos in TARGET["active_site"]:
        if not lo <= pos <= hi:
            continue
        i = (pos - lo) * 3
        if i + 3 > len(out):
            continue
        was = translate(out[i:i + 3], stop_at_stop=False) or "?"
        out = out[:i] + DEAD_SITE_CODON + out[i + 3:]
        changed.append("%s%d%s" % (was, pos, "A"))
    if changed:
        msgs.append(("info", "Active site destroyed in the emitted sequence: %s (alanine substituted at "
                     "each). Translate the CDS to confirm. The residue numbers come from the library's "
                     "annotation of %s, so check them against the RefSeq record before synthesis: an "
                     "inactivation that misses leaves a live enzyme, and one that lands on a structural "
                     "residue can cost the epitope its fold."
                     % (", ".join(changed), TARGET["refseq"])))
    else:
        msgs.append(("warn", "No annotated active-site residue falls inside this payload's window, so "
                     "nothing was inactivated. The construct may retain enzymatic activity: confirm "
                     "before expressing it in liver."))
    return out, msgs


def build_design(cfg: Config, catalytic_start: int = 0) -> Design:
    (program, payload, backbone, capsid, prom, polya, detarget,
     marker, hinge, costim, route) = resolve_parts(cfg)

    pay = PAYLOADS[payload]
    gate: Gate = run_gate(cfg, payload, catalytic_start)
    msgs: List[Tuple[str, str]] = []
    window = epitope_window(payload, catalytic_start)
    is_caar = pay["arm"] == "deletion"
    is_fc = payload == "HMGCR-CD-Fc"

    # ---- the coding sequence that actually goes in -------------------
    goi_override = ""
    if "goi" in cfg.overrides:
        goi_override, _ = clean_sequence(cfg.overrides["goi"])
        if not goi_override:
            raise ValueError("Override for 'goi' contains no A, C, G, T or N.")

    insert, bad, cut_note = "", 0, ""
    if goi_override:
        insert, source = goi_override, "supplied construct"
    elif pay["synthetic"]:
        source = "placeholder"
    else:
        gene = input_gene(payload)
        if gate.used_patient:
            raw, bad = clean_sequence(select_cds(cfg.patient_seq, gene)[0])
            source = "patient allele"
        elif cfg.reference_seq:
            raw, bad = clean_sequence(select_cds(cfg.reference_seq, gene)[0])
            source = "reference allele"
        else:
            raw, source = "", "placeholder"
        if raw:
            insert, cut_note = cut_window(raw, window)
            if pay.get("inactivate") and window:
                insert, dead_msgs = kill_active_site(insert, window)
                msgs.extend(dead_msgs)

    # ---- layout ------------------------------------------------------
    feats: List[Feature] = []
    cassette = False

    def add(fid, name, kind, length, seq=None):
        feats.append(Feature(fid, name, kind, length, seq, cassette))

    if backbone == "aav":
        add("itr5", "5' ITR", "itr", ITR_LEN)
    else:
        add("ltr5", "5' LTR", "ltr", LTR5_LEN)
        add("psi", "Psi packaging signal", "pack", PSI_LEN)
        add("rre", "RRE", "pack", RRE_LEN)
        add("cppt", "cPPT/CTS", "pack", CPPT_LEN)
    cassette = True

    add("prom", prom + " promoter", "promoter", PROMOTERS[prom])
    if cfg.kozak:
        add("kozak", "Kozak", "reg", len(KOZAK_SEQ), KOZAK_SEQ)
    if is_caar:
        add("lead", "CD8a signal peptide", "domain", SIGNAL_PEPTIDES["CD8a"])
    elif is_fc:
        add("lead", "IgK signal peptide", "domain", SIGNAL_PEPTIDES["IgK"])
    elif window and not pay["synthetic"] and not goi_override:
        # A window cut at residue 460 has no start codon, and nothing upstream supplies one
        # here: a signal peptide would, but this payload has none because it is not
        # secreted. Without this the cassette would have a Kozak sequence in front of a
        # fragment that cannot be translated from, which is a construct that looks right in
        # every length check and expresses nothing.
        add("start", "ATG (start codon for the fragment)", "reg", 3, "ATG")

    label = payload if pay["synthetic"] else "%s %s" % (payload, source)
    if cut_note:
        label += " (%s)" % cut_note
    # The placeholder length is the window's, not the gene's: an antigen payload carries a
    # fragment, and sizing the placeholder from the whole gene would overstate the cassette
    # by more than the AAV budget on every run with no sequence supplied.
    goi_len = (window[1] - window[0] + 1) * 3 if (window and not pay["synthetic"]) else pay["cds"]
    add("goi", label, "cds", len(insert) or goi_len, insert or None)

    if is_caar:
        msgs.append(("info", "The displayed domain keeps its native active site. There is nothing for "
                     "it to catalyse on the outside of a T cell, and the receptor has to present the "
                     "surface this patient's autoantibody binds, so substituting residues in it would "
                     "risk the epitope for no benefit."))
        add("hinge", hinge, "domain", HINGES[hinge])
        if costim != "none":
            add("costim", costim + " costimulatory domain", "domain", COSTIM[costim])
        add("cd3z", "CD3zeta signalling domain", "domain", CD3Z_LEN)
    if is_fc:
        add("link", "(G4S)3 linker", "link", LINKER_LEN)
        add("fc", "IgG1 Fc (CH2-CH3)", "domain", FC_LEN)

    p2a = is_caar and marker != "none"
    if not p2a:
        add("stop", "Stop (TAA)", "stop", len(STOP_SEQ), STOP_SEQ)
    else:
        add("p2a", "P2A", "link", len(P2A_SEQ), P2A_SEQ)
        add("mark", marker, "marker", MARKERS[marker])
        add("stop", "Stop (TAA)", "stop", len(STOP_SEQ), STOP_SEQ)

    for d in detarget:
        add("dt_" + re.sub(r"\W+", "", d).lower(), d + " target sites", "detarget", DETARGET[d])
    if backbone == "lenti":
        add("wpre", "WPRE3 (short)" if cfg.sc else "WPRE", "reg",
            WPRE_SHORT_LEN if cfg.sc else WPRE_LEN)
    if polya != "none":
        add("pa", polya + " polyA", "polya", POLYA[polya])
    cassette = False
    if backbone == "aav":
        add("itr3", "3' ITR", "itr", ITR_LEN)
    else:
        add("ltr3", "3' dU3 LTR", "ltr", LTR3_LEN)

    # ---- user overrides ----------------------------------------------
    ids = {f.id for f in feats}
    for fid, raw in cfg.overrides.items():
        if fid in BUILT_IN_IDS and fid != "goi":
            raise ValueError("Element %r is built in and cannot be overridden." % fid)
        if fid not in ids:
            raise ValueError("No element with id %r in this design. Ids: %s"
                             % (fid, ", ".join(sorted(ids))))
        s, _ = clean_sequence(raw)
        if not s:
            raise ValueError("Override for %r contains no A, C, G, T or N." % fid)
        f = next(f for f in feats if f.id == fid)
        f.seq, f.length, f.custom = s, len(s), True
        if fid == "goi":
            insert = s

    pos, parts = 1, []
    for f in feats:
        if not f.seq:
            f.seq = "N" * f.length
        f.start, f.end = pos, pos + f.length - 1
        pos += f.length
        parts.append(f.seq)
    seq = "".join(parts)

    # ---- design checks -----------------------------------------------
    msgs.extend(gate.findings)
    if not gate.cleared:
        msgs.append(("error", "The gate did not clear this arm for this patient. The cassette below is "
                     "laid out so the design can be inspected and the reasons read; it is not a design "
                     "to take forward. See the gate report."))
    if bad:
        msgs.append(("warn", "%d non-nucleotide character(s) were removed from the supplied sequence." % bad))
    if not insert:
        msgs.append(("warn", "No sequence supplied for %s, so a %s bp placeholder is used. Supply "
                     "--patient and --reference for an antigen payload, or --override goi=FILE for a "
                     "synthetic construct." % (payload, format(goi_len, ","))))
    else:
        check_insert(msgs, insert, payload,
                     fragment=bool(window and not pay["synthetic"] and not goi_override))
        if is_caar:
            msgs.append(("info", "The receptor's domains carry typical lengths and are written as N "
                         "until verified sequences are supplied. Keep the antigen ectodomain, hinge, "
                         "costimulatory and CD3zeta domains in one reading frame."))
    if pay["note"]:
        msgs.append(("info", pay["note"]))
    if window and not pay["synthetic"]:
        msgs.append(("info", "Payload window: residues %d-%d of %s, so the construct carries %d bp of "
                     "coding sequence rather than the whole %s bp gene."
                     % (window[0], window[1], TARGET["gene"],
                        (window[1] - window[0] + 1) * 3, format(TARGET["cds"], ","))))

    # capacity
    cas = sum(f.length for f in feats if f.in_cassette)
    B = BACKBONES[backbone]
    limit = B["sc_limit"] if (cfg.sc and backbone == "aav") else B["limit"]
    what = ("self-complementary AAV (about 2.4 kb)" if (cfg.sc and backbone == "aav")
            else "%s (about %.1f kb)" % (B["name"], B["limit"] / 1000.0))
    n = format(cas, ",")
    if cas > limit:
        msgs.append(("error", "Cassette is %s bp, above the %s limit. An oversized AAV genome is "
                     "truncated rather than packaged intact; an oversized lentiviral genome costs "
                     "titre." % (n, what)))
    elif cas > (B["sc_limit"] if (cfg.sc and backbone == "aav") else B["warn"]):
        msgs.append(("warn", "Cassette is %s bp, close to the %s limit. No headroom left for further "
                     "regulatory elements." % (n, what)))
    else:
        msgs.append(("info", "Cassette: %s bp (%s limit); %s bp spare."
                     % (n, what, format(limit - cas, ","))))

    # capsid, compartment and detargeting
    cap = CAPSIDS[capsid]
    msgs.append(("info", "%s %s targets %s, route %s. %s"
                 % ("Envelope" if backbone == "lenti" else "Capsid", capsid, cap["tissue"],
                    cap["route"], cap["note"])))
    if program == "tolerance":
        if prom not in LIVER_PROMOTERS:
            msgs.append(("warn", "%s is not a liver-specific promoter, and hepatocyte-restricted "
                         "expression is the mechanism of this arm: presentation in the liver is what "
                         "makes the antigen tolerogenic. Expressed elsewhere, the same antigen can "
                         "prime instead of tolerise, which is the opposite of the intent." % prom))
        if not any(d in IMMUNE_DETARGET for d in detarget):
            msgs.append(("warn", "No miR-142 target sites. They suppress expression in haematopoietic "
                         "cells, which keeps the antigen out of the professional antigen-presenting "
                         "cells that would present it immunogenically. For a tolerance cassette this is "
                         "close to load-bearing: add miR-142x4."))
        if any(d in LIVER_DETARGET for d in detarget):
            msgs.append(("error", "miR-122 target sites suppress hepatic expression, and hepatic "
                         "expression is this arm's entire mechanism. Remove them."))
    if program == "shield":
        if prom not in MUSCLE_PROMOTERS:
            msgs.append(("warn", "%s is not a muscle-specific promoter. The shield has to sit on the "
                         "sarcolemma of the fibres being attacked, and a complement brake expressed "
                         "elsewhere protects tissue that is not under attack." % prom))
        if not any(d in LIVER_DETARGET for d in detarget):
            msgs.append(("info", "No hepatic detargeting. Systemic AAV deposits heavily in liver; "
                         "miR-122 target sites reduce expression there and cost 44 bp."))
    if program == "deletion" and route != "ex-vivo":
        msgs.append(("error", "The deletion arm is an ex vivo T-cell product: the vector transduces "
                     "cells in manufacturing and is never administered. Route --ex-vivo."))
    if cfg.sc and backbone == "lenti":
        msgs.append(("warn", "Self-complementary packaging is an AAV property; on a lentiviral backbone "
                     "the flag only shortened the WPRE. Drop it."))

    msgs.sort(key=lambda m: ("error", "warn", "info").index(m[0]))

    allele = {"patient": "pt", "reference": "ref"}.get(gate.allele, "na")
    stem = {"aav": "pAAV", "lenti": "pLV"}[backbone]
    auto = "%s-%s>%s-%s%s" % (stem, prom, payload.replace("-", ""), allele,
                              "-" + gate.bin_id if gate.bin_id else "")
    return Design(cfg.name.strip() or auto, program, payload, capsid, backbone, feats, seq,
                  msgs, gate, cfg.basis)
