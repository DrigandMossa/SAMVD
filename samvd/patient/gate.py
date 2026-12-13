"""The eligibility gate: is this arm right for this patient, and whose sequence goes in?

Two questions, asked in that order, because the second one does not arise until the first
is answered.

IS THIS ARM RIGHT FOR THIS PATIENT?  An antigen-specific vector is built against one
autoantigen.  Pointed at a patient whose antibody is anti-SRP, or who is seronegative, or
whose serology was never sent, it is a well-made vector aimed at nothing - and nothing in
its own output would say so, because every check downstream of the antigen choice would
pass.  So the gate refuses the tolerance and deletion arms unless the serology names HMGCR,
and it refuses the shield arm unless the biopsy shows the effector step the shield blocks.
A statin still being taken blocks the antigen-specific arms too: it is the one input that
keeps raising the antigen the design is trying to make unremarkable.

WHOSE SEQUENCE GOES IN?  Two opposite rules, by payload, and the opposition is the point:

  identity - the payload is an ANTIGEN. The patient's own allele is preferred, because a
      private epitope that the reference does not carry is an instruction the construct
      would leave standing. Classification does not gate it: there is no function for an
      unproven variant to compromise.
  function - the payload is a PROTEIN THAT HAS TO WORK, and the augmentation rule applies
      unchanged. Unclassified means reference, because an unproven variant in a complement
      regulator buys nothing and can cost the fibre its protection.

Collapsing those into one default would be wrong in one direction or the other for half the
catalogue, and wrong invisibly.
"""

from typing import List, Tuple

from ..model import Config, Gate
from ..parts.immunology import (AAV_NAB_PERMISSIVE, ANTIBODIES, CK_VERY_HIGH,
                                COMPLEMENT_EVIDENCE, IGG_HALF_LIFE_DAYS, MONITORING,
                                RE_EXPOSURE, source)
from ..parts.payloads import PAYLOADS, region_map
from ..parts.programs import PROGRAMS
from . import epitope as epi
from . import hla
from .parse import looks_like_cds, select_cds
from .variants import call_variants, expected_refseq, input_gene

BENIGN = {"benign", "likely-benign"}
EXCLUDING_REGIONS: dict = {}          # functional payloads here have no excluded region yet


def run_gate(cfg: Config, payload: str, catalytic_start: int = 0) -> Gate:
    p = PAYLOADS[payload]
    # Validate the region override first, so a bad value fails here rather than part-way
    # through variant calling and so a value that cannot apply is reported, not discarded.
    region_map(payload, catalytic_start)

    rule = p["allele_rule"]
    g = Gate(payload=payload, gene=input_gene(payload),
             allele="n-a" if rule == "none" else "reference", rule=rule, tier="blocked",
             profile=cfg.profile)
    find: List[Tuple[str, str]] = g.findings
    prof = cfg.profile

    # ---- 1. is this arm aimed at something this patient has? ---------
    antigen_specific = bool(p["antigen"])
    if antigen_specific:
        if prof.antibody == "unknown":
            find.append(("error", "No autoantibody result supplied, and %s is built against %s. The "
                         "antigen-specific arms are not designed blind: a vector aimed at the wrong "
                         "antigen fails every clinical endpoint while passing every design check. "
                         "Send the serology, or use the shield arm, which does not need it."
                         % (payload, p["antigen"])))
            g.cleared = False
        elif ANTIBODIES[prof.antibody]["antigen"] != p["antigen"]:
            other = ANTIBODIES[prof.antibody]
            if other["antigen"]:
                find.append(("error", "Patient's antibody is %s, so the autoantigen here is %s and not "
                             "%s, which is what %s is built against. %s"
                             % (prof.antibody, other["antigen"], p["antigen"], payload,
                                other["note"])))
            else:
                find.append(("error", "Patient is %s, so there is no identified autoantigen for this "
                             "arm to address. %s" % (prof.antibody, other["note"])))
            g.cleared = False
        else:
            find.append(("info", "Patient's antibody is %s and this payload is built against %s. %s"
                         % (prof.antibody, p["antigen"], ANTIBODIES[prof.antibody]["note"])))
    else:
        find.append(("info", "%s is antigen-agnostic: it blocks the effector step rather than the "
                     "instruction, so it does not depend on which autoantibody the patient has. It is "
                     "the only arm available in seronegative disease." % payload))
        if prof.antibody in ("seronegative", "unknown"):
            find.append(("info", "Serology is %s, which does not exclude this arm. What it does exclude "
                         "is any claim that the antibody is being addressed: it is not."
                         % prof.antibody))

    # ---- 2. is the antigen drive still being fed? --------------------
    if prof.statin == "ongoing":
        level = "error" if antigen_specific else "warn"
        find.append((level, "The statin is still being taken. Statins upregulate HMGCR, and regenerating "
                     "fibres express it most strongly, so continued exposure keeps raising the antigen "
                     "that drives the response%s. Discontinuation comes first; where lipid lowering is "
                     "still needed, the non-statin agents do not carry this association."
                     % (" and any tolerising or depleting campaign is working against it"
                        if antigen_specific else "")))
        if antigen_specific:
            g.cleared = False
    elif prof.statin == "unknown":
        find.append(("warn", "Statin status not supplied. It decides whether the antigen is still being "
                     "driven, so it is not an optional field for an antigen-specific design."))
    elif prof.statin == "never" and prof.antibody == "anti-HMGCR":
        find.append(("info", "Anti-HMGCR myopathy without statin exposure. The antibody and the antigen "
                     "are the same, so the design is unchanged; what changes is that there is no "
                     "exposure to withdraw, and these patients have tended to be younger and to "
                     "respond less completely to immunosuppression."))
    elif prof.statin == "stopped":
        find.append(("info", "Statin discontinued. The initiating exposure is removed; the antibody "
                     "response is not, which is why a vector is being designed at all."))

    # ---- 3. HLA, read only for peptide presentation ------------------
    find.extend(hla.risk_allele_notes(prof.hla_drb1, prof.antibody))
    ok, f = hla.restriction_check(payload, prof.hla_drb1)
    find.extend(f)
    if not ok:
        g.cleared = False

    # ---- 4. the effector step, for the arm aimed at it ---------------
    if PAYLOADS[payload]["arm"] == "shield":
        level, text = COMPLEMENT_EVIDENCE[prof.biopsy_c5b9]
        find.append((level, text))
        if level == "error":
            g.cleared = False

    # ---- 5. will the vector arrive? ----------------------------------
    if p["vector"] == "aav":
        if prof.aav_nab is None:
            find.append(("warn", "No anti-AAV neutralising antibody titre supplied. Pre-existing "
                         "antibodies are common in adults and neutralise a systemic dose outright, so "
                         "this is a screening result to have before manufacturing, not after."))
        elif prof.aav_nab > AAV_NAB_PERMISSIVE:
            find.append(("error", "Anti-AAV neutralising titre is 1:%g, above the 1:%g usually taken as "
                         "permissive for systemic dosing. Re-screen against the specific capsid chosen "
                         "here: titres are capsid-specific and cross-reactivity is partial, so another "
                         "capsid in the catalogue may still be usable."
                         % (prof.aav_nab, AAV_NAB_PERMISSIVE)))
            g.cleared = False
        else:
            find.append(("info", "Anti-AAV neutralising titre 1:%g, at or below the 1:%g usually taken "
                         "as permissive. Confirm it against this capsid."
                         % (prof.aav_nab, AAV_NAB_PERMISSIVE)))
    else:
        find.append(("info", "Lentiviral and ex vivo: nothing is administered but the finished cells, so "
                     "anti-capsid serology does not apply."))

    # ---- 6. a payload that must not be built -------------------------
    if p.get("catalytic"):
        find.append(("error", "%s keeps a live HMGCR active site. Expressed in hepatocytes that is a "
                     "constitutive cholesterol-synthesis gene, given to a patient whose statin was "
                     "suppressing exactly that pathway, and it cannot be withdrawn once dosed. Use the "
                     "active-site-dead payload, which carries the same epitopes." % payload))
        g.cleared = False

    # ---- 7. whose sequence goes in -----------------------------------
    if rule == "none":
        find.append(("info", "%s is a synthetic construct, not a gene the patient carries: there is no "
                     "patient allele to choose. Supply it with --override goi=FILE." % payload))
    else:
        _allele_question(cfg, g, payload, catalytic_start)

    # ---- 8. does the construct contain what is being attacked? -------
    if p.get("epitope"):
        rule_text = epi.membrane_rule(p["arm"])
        if rule_text:
            find.append(("info", "Why the membrane region is the wrong window for the %s arm: %s"
                         % (p["arm"], rule_text)))
        ok, f = epi.check_mapping(payload, prof.epitope_domain, catalytic_start)
        find.extend(f)
        if not ok:
            g.cleared = False
            alt = epi.alternative_payloads(payload, prof.epitope_domain, catalytic_start)
            if alt:
                find.append(("info", "Payload(s) in this arm whose window does contain the mapped "
                             "region: %s." % ", ".join(alt)))
            else:
                find.append(("error", "No payload in this arm has a window containing the mapped "
                             "region. The construct has to be built against it; this is a new "
                             "construct, not a catalogue choice."))

    # ---- 9. what this arm cannot do by itself ------------------------
    _timeline_notes(g, cfg)

    if g.cleared:
        g.tier = "antigen-specific" if antigen_specific else "antigen-agnostic"
    else:
        g.tier = "blocked"
    return g


def _allele_question(cfg: Config, g: Gate, payload: str, catalytic_start: int) -> None:
    """Resolve patient versus reference allele under this payload's rule."""
    p = PAYLOADS[payload]
    find = g.findings
    gene = input_gene(payload)
    identity = p["allele_rule"] == "identity"

    pat = select_cds(cfg.patient_seq, gene)[0]
    ref = select_cds(cfg.reference_seq, gene)[0]

    if not pat:
        if (cfg.patient_seq or "").strip():
            find.append(("warn", "A patient sequence was supplied but no A, C, G, T or N could be read "
                         "from it, so the reference %s allele is used. Check the path, and that the "
                         "file is nucleotide FASTA rather than protein or a binary format." % gene))
        elif identity:
            find.append(("warn", "No patient %s sequence supplied, so the construct is built from the "
                         "reference allele. For an antigen payload that is a real gap rather than a "
                         "neutral default: a coding difference inside the epitope window would be an "
                         "epitope the construct does not contain, and without the sequence there is no "
                         "way to know whether one exists. Supply --patient and --reference." % gene))
        else:
            find.append(("info", "No patient %s sequence supplied, so the reference allele is used. For "
                         "a functional payload that is usually the right molecule anyway." % gene))
        return
    if not ref:
        find.append(("error", "A patient sequence was supplied without --reference, so no difference can "
                     "be called and the patient allele cannot be placed. Reference allele is used. "
                     "Fetch %s." % expected_refseq(payload)))
        return

    for label, seq in (("patient", pat), ("reference", ref)):
        ok, why = looks_like_cds(seq)
        if not ok:
            find.append(("error", "The %s %s sequence is not a usable CDS: %s. Reference allele is used."
                         % (label, gene, why)))
            return

    variants, f = call_variants(pat, ref, payload, cfg.classifications, catalytic_start)
    g.variants = variants
    find.extend(f)
    fatal = any(level == "error" for level, _ in f)

    if identity:
        inside, outside = epi.split_variants(payload, variants, catalytic_start)
        g.epitope = inside
        if fatal:
            find.extend(epi.coverage_findings(payload, inside, outside, using_patient=False))
            return
        if not variants:
            find.append(("info", "Patient %s is identical to the reference across the coding sequence, "
                         "so the two constructs would be the same molecule and the reference is used. "
                         "The identity rule is satisfied, not waived: there is nothing private to "
                         "carry." % gene))
            return
        g.allele = "patient"
        find.extend(epi.coverage_findings(payload, inside, outside, using_patient=True))
        find.extend(epi.classification_note(inside, cfg.classifications))
        find.extend(epi.verify_dead_site(pat, ref))
        for v in variants:
            if v.known:
                find.append(("warn", "%s is on the watch list: %s. It does not block an antigen payload, "
                             "but it belongs in the record." % (v.label, v.known)))
        labels = {v.label for v in variants}
        match = next((b for b, vs in cfg.bins.items() if set(vs) == labels), "")
        if match:
            g.bin_id = match
            find.append(("info", "Patient coding haplotype matches qualified bin %s, so a stocked "
                         "antigen vector covers this patient with no bespoke campaign." % match))
        elif inside:
            find.append(("warn", "Patient haplotype (%s) matches no qualified bin and carries %d "
                         "difference(s) inside the epitope window, so the construct is specific to this "
                         "patient: a dedicated production campaign with its own release panel. Adding "
                         "this haplotype to the panel is the cheaper route if others share it."
                         % (", ".join(sorted(labels)), len(inside))))
        else:
            find.append(("info", "Patient haplotype (%s) matches no qualified bin, but every difference "
                         "lies outside the epitope window, so a stocked reference-window construct "
                         "carries the same epitopes. No bespoke campaign is needed for antigen reasons."
                         % ", ".join(sorted(labels))))
        return

    # functional payload: the augmentation rule, unchanged
    blocked = fatal
    if not variants:
        find.append(("info", "Patient %s is identical to the reference, so patient-derived and reference "
                     "payloads would be the same molecule and the reference is used." % gene))
        blocked = True
    for v in variants:
        if v.region in EXCLUDING_REGIONS:
            find.append(("error", "%s is in the %s region: %s. Patient allele excluded."
                         % (v.label, v.region, EXCLUDING_REGIONS[v.region])))
            blocked = True
        if v.known:
            find.append(("error", "%s is on the watch list: %s. Patient allele excluded."
                         % (v.label, v.known)))
            blocked = True
        if v.classification not in BENIGN:
            find.append(("error" if v.classification != "unclassified" else "warn",
                         "%s is classified %s. For a payload that has to work, only benign or "
                         "likely-benign differences may be delivered, so the reference allele is used."
                         % (v.label, v.classification)))
            blocked = True
    if blocked:
        return
    g.allele = "patient"
    labels = {v.label for v in variants}
    match = next((b for b, vs in cfg.bins.items() if set(vs) == labels), "")
    if match:
        g.bin_id = match
        find.append(("info", "Patient coding haplotype matches qualified bin %s." % match))
    else:
        find.append(("warn", "Patient haplotype (%s) matches no qualified bin, so this routes to a "
                     "dedicated campaign. For a functional payload the reference allele is a legitimate "
                     "alternative and usually the faster one." % ", ".join(sorted(labels))))


def _timeline_notes(g: Gate, cfg: Config) -> None:
    """What the chosen arm cannot do on its own, stated where it cannot be missed."""
    find = g.findings
    prof = cfg.profile
    arm = PAYLOADS[g.payload]["arm"]

    if arm == "tolerance":
        find.append(("warn", "Tolerance acts on the repertoire, not on the antibody. Existing plasma "
                     "cells keep secreting and circulating IgG has a half-life of about %d days, so "
                     "nothing in this arm lowers titre quickly and nothing in it protects a fibre this "
                     "month. On its own it is maintenance; for active disease pair it with depletion or "
                     "with the shield (see --regimen)." % IGG_HALF_LIFE_DAYS))
    if arm == "deletion":
        find.append(("info", "Deleting the B cells removes the source of the antibody, not the antibody: "
                     "expect titre to fall over weeks, set by immunoglobulin half-life. Long-lived "
                     "plasma cells carry little surface immunoglobulin, so a receptor that finds B cells "
                     "may not find them, and persistent titre after a good depletion does not mean the "
                     "product failed."))
    if arm == "shield":
        find.append(("info", "The shield changes no immune instruction: the autoantibody continues to be "
                     "made and to bind. Creatine kinase and strength are the endpoints that can move "
                     "here; titre is not, and should not be used to judge this arm."))

    if prof.ck is not None and prof.ck >= CK_VERY_HIGH and arm == "tolerance":
        find.append(("warn", "Creatine kinase is %g U/L. This is active, ongoing necrosis, and the "
                     "tolerance arm alone will not reach it on any useful timescale. Induction first."
                     % prof.ck))
    if prof.titer is not None and prof.titer > 0 and arm == "tolerance":
        find.append(("info", "Baseline titre recorded (%g %s). Titre tracks disease activity in this "
                     "myopathy, so it is the pharmacodynamic endpoint for this arm - over months, and "
                     "against this baseline." % (prof.titer, prof.titer_unit or "units")))
    if prof.ck is None:
        find.append(("warn", "No creatine kinase supplied. It is the cheapest measure of whether this "
                     "disease is active right now, and activity decides whether a slow arm is "
                     "appropriate at all."))

    _reversibility_note(g, arm)
    _monitoring_note(g, arm)
    _antigen_availability_note(g, arm)
    if arm == "tolerance":
        find.append(("info", "Statin re-exposure. " + RE_EXPOSURE))


def _reversibility_note(g: Gate, arm: str) -> None:
    """Which arm can be stopped, and which one cannot.  The three arms are offered as
    parallel choices and they are not parallel in this respect."""
    prog = PROGRAMS.get(arm, {})
    reversible = prog.get("reversible")
    if reversible is None:
        return
    level = "info" if reversible else "warn"
    g.findings.append((level, "Reversibility: %s" % prog.get("reversible_note", "")))


def _monitoring_note(g: Gate, arm: str) -> None:
    """What to measure after the dose, and the reading that counts as this arm failing.

    The entry gate answers whether the vector arrives.  It does not answer whether the arm
    worked, and an arm with no schedule for detecting its own failure mode cannot be said
    to have succeeded either.
    """
    plan = MONITORING.get(arm)
    if not plan:
        return
    weeks = ", ".join(str(w) for w in plan["weeks"])
    g.findings.append(("info", "Monitoring after dosing, at weeks %s: %s. %s"
                       % (weeks, "; ".join(plan["measure"]), plan["note"])))
    g.findings.append(("warn", "This arm counts as failed when: %s" % plan["failure"]))


def _antigen_availability_note(g: Gate, arm: str) -> None:
    """Instruction 1 of four, and the one no arm in this catalogue addresses.

    The README admitted this and the README stays behind; the decision trail travels with
    the design, so it belongs here.
    """
    g.findings.append((
        "warn",
        "Antigen availability is not addressed by any arm in this catalogue. Statins "
        "upregulate HMGCR and regenerating fibres express it most strongly, so the damage "
        "itself keeps raising the antigen that drives the damage. Withdrawing the statin "
        "removes the initiating push and not the loop, and nothing designed here lowers "
        "antigen in the muscle. Of the four instructions this disease issues, this design "
        "acts on the CD4 instruction, the B-cell instruction and the effector step, and "
        "leaves the first one running. Patient IgG transferred into mice produces weakness "
        "(%s), so the loop is not hypothetical." % source("passive_transfer")))


def gate_lines(g: Gate, catalytic_start: int = 0) -> List[str]:
    """Readable gate transcript for the report and the console."""
    p = PAYLOADS[g.payload]
    out = ["Arm: %s" % PROGRAMS[p["arm"]]["name"],
           "Payload: %s (%s)" % (g.payload, g.gene),
           "Allele rule: %s" % g.rule,
           "Allele delivered: %s" % g.allele,
           "Decision: %s%s" % ("cleared" if g.cleared else "NOT CLEARED",
                               "  [bin %s]" % g.bin_id if g.bin_id else "")]
    if p["regions"]:
        out.append("Region map: " + ", ".join("%d-%d %s" % r
                                              for r in region_map(g.payload, catalytic_start)))
    window = epi.window_of(g.payload, catalytic_start)
    if window:
        out.append("Payload window: residues %d-%d (%s)"
                   % (window[0], window[1], p.get("epitope_name", "window")))
    if g.variants:
        out.append("Coding differences:")
        for v in g.variants:
            out.append("  %-10s %-26s %s%s" % (v.label, v.region, v.classification,
                                               "  <- " + v.known if v.known else ""))
    elif p["allele_rule"] != "none":
        out.append("Coding differences: none")
    if g.epitope:
        out.append("Inside the window: " + ", ".join(v.label for v in g.epitope))
    return out
