"""Argument parsing, the catalogue listing, and Config construction."""

import argparse
from typing import List

from ..model import Config
from ..parts.elements import (BACKBONES, CAPSIDS, DETARGET, MARKERS, POLYA, PROMOTERS)
from ..parts.immunology import ANTIBODIES, RISK_ALLELES
from ..parts.payloads import PAYLOADS, TARGET
from ..parts.programs import PROGRAMS, REGIMENS
from ..patient.parse import read_arg, read_bins, read_classifications
from ..patient.profile import FIELDS, read_profile
from ..version import __version__


def print_catalog() -> None:
    print("Arms and their payloads:")
    for k, v in PROGRAMS.items():
        print("  %-10s %s" % (k, v["name"]))
        print("             backbone: %s via %s, %s, promoter %s"
              % (v["vector"], v["capsid"], v["route"], v["promoter"]))
        print("             payloads: %s (default %s)" % (", ".join(v["payloads"]), v["default"]))
        print("             %s" % v["tip"])
    print("\nTwo-vector regimens (--regimen):")
    for k, v in REGIMENS.items():
        print("  %-16s %s\n                   %s" % (k, v["name"], v["tip"]))
    print("\nPayload library:")
    for k, p in PAYLOADS.items():
        approx = "" if p.get("verified_length") else " approx"
        win = "%d-%d" % p["epitope"] if p.get("epitope") else "-"
        print("  %-21s %-9s %-8s %-9s %5s bp%s  window %-8s %s"
              % (k, p["arm"], p["vector"], p["allele_rule"], format(p["cds"], ","), approx,
                 win, p["refseq"]))
    print("\nAutoantigen: %s, %s bp / %d aa, %s. Membrane about %d-%d, catalytic about %d-%d."
          % (TARGET["gene"], format(TARGET["cds"], ","), TARGET["aa"], TARGET["locus"],
             TARGET["membrane"][0], TARGET["membrane"][1],
             TARGET["catalytic"][0], TARGET["catalytic"][1]))
    print("\nAutoantibodies recognised in the profile: %s" % ", ".join(ANTIBODIES))
    print("Class II alleles with a note in the library: %s" % ", ".join(RISK_ALLELES))
    print("\nCapsids and envelopes:")
    for k, c in CAPSIDS.items():
        print("  %-11s %-8s %-28s %s" % (k, c["backbone"], c["tissue"], c["route"]))
    print("\nBackbone limits:")
    for k, b in BACKBONES.items():
        print("  %-7s %-32s limit %s bp" % (k, b["name"], format(b["limit"], ",")))
    for label, opts in (("Promoters", PROMOTERS), ("PolyA", POLYA),
                        ("Detargeting", DETARGET), ("Markers", MARKERS)):
        print("%s: %s" % (label, ", ".join(opts)))
    print("\nProfile fields (--profile FILE, one 'key: value' per line):")
    for k, v in FIELDS.items():
        print("  %-15s %s" % (k, v))


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="samvd",
        description="Vector designer for statin-associated autoimmune myopathy "
                    "(anti-HMGCR immune-mediated necrotizing myopathy): rewrite the CD4 "
                    "instruction, delete the B-cell instruction, or block the effector step.",
        epilog="Run with no arguments to open the graphical window. --friendly for a guided "
               "walkthrough in plain language. --list for the catalogue.")
    p.add_argument("--gui", action="store_true",
                   help="open the graphical window (the default with no arguments)")
    p.add_argument("--friendly", action="store_true",
                   help="guided walkthrough in plain language: answer a few questions and "
                        "see which designs fit and why (start here if the catalogue means "
                        "nothing to you yet)")
    p.add_argument("--auto", action="store_true",
                   help="with --friendly: run without questions, taking the default answer "
                        "each time")
    p.add_argument("--wizard", action="store_true",
                   help="answer text prompts for every catalogue choice instead")
    p.add_argument("--list", action="store_true", help="list arms, payloads, parts, then exit")
    p.add_argument("--gate", action="store_true",
                   help="run the eligibility gate and print the decision trail, build nothing")

    p.add_argument("--program", default="tolerance",
                   help="tolerance, deletion or shield (default: tolerance)")
    p.add_argument("--payload", default="", help="payload key (default depends on the arm)")
    p.add_argument("--regimen", default="",
                   help="build a whole two-vector regimen: " + ", ".join(REGIMENS))

    p.add_argument("--profile", default="", metavar="FILE",
                   help="patient immune profile: antibody, titer, ck, hla-drb1, statin, "
                        "biopsy-c5b9, aav-nab, epitope-domain. See --list for the field list")
    p.add_argument("--patient", default="", metavar="FILE",
                   help="patient CDS for the payload's gene (HMGCR for the antigen arms), as a "
                        "FASTA/text file or a sequence")
    p.add_argument("--reference", default="", metavar="FILE", help="matching reference CDS")
    p.add_argument("--classify", default="", metavar="FILE",
                   help="TSV of 'variant<TAB>classification'; decides the allele for a functional "
                        "payload, recorded but not decisive for an antigen payload")
    p.add_argument("--vcf", default="", metavar="FILE",
                   help="compare a VCF (plain or .gz): a two-sample file with a healthy and an affected sample, or "
                        "one sample. Reports differences in the genes samvd uses and writes a --classify template "
                        "from any ClinVar values, then exits")
    p.add_argument("--normal-vcf", default="", metavar="FILE", help="healthy-sample VCF, when it is a separate file")
    p.add_argument("--normal-sample", default="", help="name of the healthy sample column in the VCF")
    p.add_argument("--affected-sample", "--tumor-sample", "--tumour-sample", dest="affected_sample", default="",
                   help="name of the affected-sample column in the VCF")
    p.add_argument("--vcf-filtered", action="store_true", help="also use sites that did not PASS the caller's filters")
    p.add_argument("--min-depth", type=int, default=10,
                   help="reads needed in the healthy sample to call a variant absent there (default: 10)")
    p.add_argument("--bins", default="", metavar="FILE",
                   help="TSV of 'bin_id<TAB>variant[,variant...]' defining the qualified panel")
    p.add_argument("--catalytic-start", type=int, default=0, metavar="N",
                   help="move the first residue of the catalytic domain in the region map and in "
                        "the payload window; must be inside the protein")

    p.add_argument("--capsid", default="", help="capsid or envelope (default depends on the arm)")
    p.add_argument("--promoter", help="promoter (default depends on the arm)")
    p.add_argument("--polya", help="polyadenylation signal: synthetic, bGH, SV40 or none")
    p.add_argument("--detarget", default="",
                   help="comma-separated detargeting cassettes, or 'none' (default depends on "
                        "the arm: miR-142x4 for tolerance, miR-122x2 for shield)")
    p.add_argument("--marker", default="none", help="deletion arm only: %s" % ", ".join(MARKERS))
    p.add_argument("--hinge", default="CD8a hinge/TM", help="deletion arm only")
    p.add_argument("--costim", default="4-1BB", help="deletion arm only: 4-1BB, CD28 or none")
    p.add_argument("--route", default="", choices=["", "in-vivo", "ex-vivo"],
                   help="default depends on the arm")
    p.add_argument("--sc", action="store_true",
                   help="self-complementary AAV; halves the packaging capacity to about 2.4 kb")
    p.add_argument("--no-kozak", action="store_true", help="leave out the Kozak sequence")
    p.add_argument("--override", action="append", default=[], metavar="ID=SEQ",
                   help="replace a placeholder element with a verified sequence or file (repeatable)")

    p.add_argument("--name", default="", help="vector name (default: generated)")
    p.add_argument("--out", default=".", help="output folder (default: current folder)")
    p.add_argument("--example", metavar="DIR",
                   help="write a runnable example patient set to DIR and exit")
    p.add_argument("--strict", action="store_true",
                   help="exit with status 1 if any design check reports an error")
    p.add_argument("--version", action="version", version="%(prog)s " + __version__)
    return p


def default_detarget(program: str) -> List[str]:
    """What this arm's cassette needs when the user says nothing.

    The defaults differ by arm because they do opposite jobs: the tolerance cassette keeps
    the antigen out of haematopoietic antigen-presenting cells, the shield cassette keeps
    the payload out of the liver.  Carrying one arm's default into the other would silently
    suppress the compartment the design depends on.
    """
    return {"tolerance": ["miR-142x4"], "shield": ["miR-122x2"], "deletion": []}.get(program, [])


def _detarget_list(raw: str, program: str) -> List[str]:
    if raw.strip().lower() in ("none", "off"):
        return []
    if not raw.strip():
        return default_detarget(program)
    return [x.strip() for x in raw.split(",") if x.strip()]


def config_from_args(a: argparse.Namespace) -> Config:
    overrides = {}
    for item in a.override:
        if "=" not in item:
            raise ValueError("--override needs ID=SEQUENCE, got %r" % item)
        key, val = item.split("=", 1)
        overrides[key.strip()] = read_arg(val.strip())
    return Config(program=a.program, payload=a.payload, capsid=a.capsid,
                  promoter=a.promoter, polya=a.polya, kozak=not a.no_kozak, sc=a.sc,
                  detarget=_detarget_list(a.detarget, a.program), marker=a.marker,
                  hinge=a.hinge, costim=a.costim, route=a.route,
                  patient_seq=read_arg(a.patient), reference_seq=read_arg(a.reference),
                  profile=read_profile(a.profile),
                  classifications=read_classifications(a.classify), bins=read_bins(a.bins),
                  name=a.name, overrides=overrides)
