"""The genes samvd uses, and what the variant comparison can and cannot do with them."""

from typing import Dict

from ..parts.payloads import PAYLOADS


def genes() -> Dict[str, str]:
    out: Dict[str, str] = {}
    for key, p in PAYLOADS.items():
        if not p.get("synthetic") and p["gene"] not in out:
            out[p["gene"]] = ("the antigen in anti-HMGCR myopathy; payload %s, %s arm" % (key, p["arm"])
                              if p["gene"] == "HMGCR" else "payload %s, %s arm" % (key, p["arm"]))
    return out


CLOSING = ("\nWhat this does for a design: samvd builds a patient-derived payload only from a coding sequence that "
           "passes the eligibility gate, and it treats any variant without an explicit benign or likely-benign "
           "classification as reference. A VCF lists differences but does not supply a coding sequence, so this "
           "comparison does not change a design. Where the VCF carries ClinVar values, a --classify template is "
           "written beside the report; it still needs the patient and reference coding sequences to be used. "
           "HLA type, which matters for this disease, is not read from a VCF: use the patient profile.")
