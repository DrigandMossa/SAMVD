"""Text prompts, for when the graphical window is unavailable."""

from typing import Tuple

from ..model import Config, Profile
from ..parts.elements import PROMOTERS, capsids_for_backbone
from ..parts.immunology import ANTIBODIES, COMPLEMENT_EVIDENCE
from ..parts.payloads import PAYLOADS
from ..parts.programs import PROGRAMS
from ..patient.parse import read_arg, read_bins, read_classifications
from ..patient.profile import EPITOPE_VALUES, STATIN_VALUES, normalise_allele
from .args import default_detarget


def _ask(label: str, default: str = "") -> str:
    prompt = "%s%s: " % (label, " [%s]" % default if default else "")
    return input(prompt).strip() or default


def _ask_choice(label: str, options, default: str) -> str:
    print("  %s" % ", ".join(options))
    while True:
        value = _ask(label, default)
        for opt in options:
            if str(opt).lower() == value.lower():
                return opt
        print("  Not one of the options.")


def _ask_number(label: str):
    while True:
        raw = _ask(label)
        if not raw:
            return None
        try:
            return float(raw.replace(",", "").split()[0])
        except (ValueError, IndexError):
            print("  Give a number, or leave it blank.")


def _ask_path(label: str, reader=read_arg, default: str = ""):
    """Prompt until the answer is usable, rather than discarding the whole session.

    read_arg rejects a path that does not exist instead of treating it as a sequence.
    Letting that propagate would throw away every answer given so far over one typo.
    """
    while True:
        value = _ask(label, default)
        try:
            return reader(value)
        except (ValueError, OSError) as exc:
            print("  %s" % exc)


def _ask_profile() -> Profile:
    print("\nPatient immune profile. Blank means not known, and the gate treats not known as a\n"
          "reason to stop rather than a reason to proceed.\n")
    p = Profile()
    p.antibody = _ask_choice("Autoantibody", list(ANTIBODIES), "unknown")
    p.titer = _ask_number("Anti-HMGCR titre (blank to skip)")
    if p.titer is not None:
        p.titer_unit = _ask("Titre unit", "units")
    p.ck = _ask_number("Creatine kinase, U/L (blank to skip)")
    while True:
        raw = _ask("HLA-DRB1 alleles, comma separated (blank for none)")
        try:
            p.hla_drb1 = [normalise_allele(a) for a in raw.replace(";", ",").split(",") if a.strip()]
            break
        except ValueError as exc:
            print("  %s" % exc)
    p.statin = _ask_choice("Statin", list(STATIN_VALUES), "unknown")
    p.biopsy_c5b9 = _ask_choice("Sarcolemmal C5b-9 on biopsy", list(COMPLEMENT_EVIDENCE), "not-done")
    p.aav_nab = _ask_number("Anti-AAV neutralising titre, reciprocal dilution (blank to skip)")
    p.epitope_domain = _ask_choice("Autoantibody epitope mapping", list(EPITOPE_VALUES), "unmapped")
    return p


def wizard() -> Tuple[Config, str]:
    print("samvd - vector designer for statin-associated autoimmune myopathy\n")
    program = _ask_choice("Arm", list(PROGRAMS), "tolerance")
    P = PROGRAMS[program]
    payload = _ask_choice("Payload", P["payloads"], P["default"])
    pay = PAYLOADS[payload]
    print("\n%s\n" % pay["note"])

    profile = _ask_profile()

    patient = reference = ""
    if pay["allele_rule"] == "none":
        print("\n%s is a synthetic construct: there is no patient allele to insert." % payload)
    else:
        gene = "HMGCR" if pay["allele_rule"] == "identity" else pay["gene"]
        print("\nReference to fetch for %s: %s" % (gene, pay["refseq"]))
        if pay["allele_rule"] == "identity":
            print("This is an antigen payload, so the patient's own allele is the one wanted:")
            print("a difference inside the epitope window is an epitope the reference misses.")
        patient = _ask_path("Patient %s CDS (file or sequence, blank to use the reference)" % gene)
        if patient:
            reference = _ask_path("Reference %s CDS (file or sequence)" % gene)

    classify = _ask_path("Classification TSV (blank for none)", read_classifications)
    bins = _ask_path("Haplotype bin TSV (blank for none)", read_bins)

    capsid = _ask_choice("Capsid or envelope", capsids_for_backbone(P["vector"]), P["capsid"])
    promoter = _ask_choice("Promoter", list(PROMOTERS), P["promoter"])
    detarget = _ask("Detargeting cassettes, comma separated or none",
                    ",".join(default_detarget(program)) or "none")
    marker = "none"
    hinge, costim = "CD8a hinge/TM", "4-1BB"
    if program == "deletion":
        hinge = _ask_choice("Hinge", ["CD8a hinge/TM", "CD28 hinge/TM"], "CD8a hinge/TM")
        costim = _ask_choice("Costimulatory domain", ["4-1BB", "CD28", "none"], "4-1BB")
        marker = _ask_choice("Marker", ["none", "tEGFR", "EGFP"], "none")
    name = _ask("Vector name (blank to generate)")
    out = _ask("Output folder", ".")

    cfg = Config(program=program, payload=payload, capsid=capsid, promoter=promoter,
                 detarget=[] if detarget.lower() in ("none", "") else
                 [x.strip() for x in detarget.split(",") if x.strip()],
                 marker=marker, hinge=hinge, costim=costim,
                 patient_seq=patient, reference_seq=reference, profile=profile,
                 classifications=classify, bins=bins, name=name)
    return cfg, out
