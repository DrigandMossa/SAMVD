"""Read the patient's immune profile from a small key-value file.

The profile is the input that makes this a designer for a patient rather than for a disease:
which autoantibody, which class II alleles, whether the statin is still being taken, whether
the biopsy actually shows the effector step the shield arm is aimed at.

Every reader here fails closed.  An unrecognised key is an error rather than a line quietly
dropped, and an unrecognised value is an error rather than a fall-back to the default,
because every one of these defaults means "not known" and the gate is built to stop at "not
known".  A typo that lands on a default would therefore turn a stop into a pass while
looking exactly like a profile that was read.
"""

import os
from typing import List

from ..model import Profile
from ..parts.immunology import ANTIBODIES, COMPLEMENT_EVIDENCE

FIELDS = {
    "antibody": "anti-HMGCR, anti-SRP, seronegative or unknown",
    "titer": "anti-HMGCR titre as a number, optionally followed by its unit",
    "ck": "creatine kinase in U/L, as a number",
    "hla-drb1": "comma-separated DRB1 alleles, e.g. 11:01,03:01",
    "statin": "ongoing, stopped, never or unknown",
    "biopsy-c5b9": "present, absent or not-done",
    "aav-nab": "anti-AAV neutralising antibody titre as a reciprocal dilution, or unknown",
    "epitope-domain": "catalytic, membrane or unmapped",
    "note": "free text, repeatable",
}
STATIN_VALUES = ("ongoing", "stopped", "never", "unknown")
EPITOPE_VALUES = ("catalytic", "membrane", "unmapped")


def normalise_allele(raw: str) -> str:
    """Accept DRB1*11:01, HLA-DRB1*11:01, DRB1_11_01 or 11:01 and return DRB1*11:01.

    Typing reports are written half a dozen ways and a design should not turn on which one
    the laboratory used.  What is not accepted is a two-digit allele group on its own:
    DRB1*11 is not DRB1*11:01, and treating it as such would claim a restriction match the
    typing never established.
    """
    s = raw.strip().upper().replace("HLA-", "").replace("_", ":")
    if not s:
        return ""
    if s.startswith("DRB1"):
        s = s[4:].lstrip("*:")
    s = s.lstrip("*")
    if ":" not in s:
        raise ValueError(
            "HLA allele %r is not specific enough: give both fields, as DRB1*11:01. An "
            "allele group on its own (DRB1*11) covers alleles that differ in what they "
            "present, so a peptide payload cannot be cleared against it." % raw.strip())
    return "DRB1*" + s


def _number(key: str, raw: str, line_no: int, path: str) -> float:
    try:
        return float(raw.replace(",", "").split()[0])
    except (ValueError, IndexError):
        raise ValueError("%s line %d: %s needs a number, got %r." % (path, line_no, key, raw))


def parse_profile(text: str, where: str = "profile") -> Profile:
    """Parse `key: value` or `key<TAB>value` lines into a Profile.  # comments allowed."""
    p = Profile()
    seen: List[str] = []
    for n, line in enumerate((text or "").splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if ":" in line and not line.split(":", 1)[0].strip().lower().startswith("hla"):
            key, raw = line.split(":", 1)
        elif "\t" in line:
            key, raw = line.split("\t", 1)
        elif line.lower().startswith("hla-drb1"):
            key, raw = "hla-drb1", line[8:].lstrip(": \t")
        else:
            parts = line.split(None, 1)
            key, raw = parts[0], (parts[1] if len(parts) > 1 else "")
        key = key.strip().lower().replace("_", "-")
        raw = raw.strip()
        if key not in FIELDS:
            raise ValueError("%s line %d: unknown field %r. Fields: %s."
                             % (where, n, key, ", ".join(sorted(FIELDS))))
        if key != "note" and key in seen:
            raise ValueError("%s line %d: %s is given twice." % (where, n, key))
        seen.append(key)

        if key == "antibody":
            match = next((a for a in ANTIBODIES if a.lower() == raw.lower()), "")
            if not match:
                raise ValueError("%s line %d: antibody %r is not one of %s."
                                 % (where, n, raw, ", ".join(ANTIBODIES)))
            p.antibody = match
        elif key == "titer":
            bits = raw.split(None, 1)
            p.titer = _number(key, raw, n, where)
            p.titer_unit = bits[1].strip() if len(bits) > 1 else ""
        elif key == "ck":
            p.ck = _number(key, raw, n, where)
        elif key == "hla-drb1":
            p.hla_drb1 = [normalise_allele(a) for a in raw.replace(";", ",").split(",") if a.strip()]
        elif key == "statin":
            if raw.lower() not in STATIN_VALUES:
                raise ValueError("%s line %d: statin %r is not one of %s."
                                 % (where, n, raw, ", ".join(STATIN_VALUES)))
            p.statin = raw.lower()
        elif key == "biopsy-c5b9":
            if raw.lower() not in COMPLEMENT_EVIDENCE:
                raise ValueError("%s line %d: biopsy-c5b9 %r is not one of %s."
                                 % (where, n, raw, ", ".join(COMPLEMENT_EVIDENCE)))
            p.biopsy_c5b9 = raw.lower()
        elif key == "aav-nab":
            p.aav_nab = None if raw.lower() in ("unknown", "") else _number(key, raw, n, where)
        elif key == "epitope-domain":
            if raw.lower() not in EPITOPE_VALUES:
                raise ValueError("%s line %d: epitope-domain %r is not one of %s."
                                 % (where, n, raw, ", ".join(EPITOPE_VALUES)))
            p.epitope_domain = raw.lower()
        elif key == "note":
            p.notes.append(raw)
    return p


def read_profile(value: str) -> Profile:
    """A path to a profile file, or the profile text itself."""
    if not value:
        return Profile()
    if os.path.isfile(value):
        with open(value, "r", encoding="utf-8", errors="replace") as fh:
            return parse_profile(fh.read(), value)
    if "\n" not in value and (os.sep in value or value.lower().endswith((".txt", ".tsv", ".profile"))):
        raise ValueError("No such file: %r." % value)
    return parse_profile(value)


def profile_lines(p: Profile) -> List[str]:
    """The profile as it was read, for the gate report."""
    titer = "not given" if p.titer is None else "%g %s" % (p.titer, p.titer_unit or "units")
    ck = "not given" if p.ck is None else "%g U/L" % p.ck
    nab = "not given" if p.aav_nab is None else "1:%g" % p.aav_nab
    return ["Antibody:        %s" % p.antibody,
            "Titre:           %s" % titer,
            "Creatine kinase: %s" % ck,
            "HLA-DRB1:        %s" % (", ".join(p.hla_drb1) or "not typed"),
            "Statin:          %s" % p.statin,
            "Biopsy C5b-9:    %s" % p.biopsy_c5b9,
            "Anti-AAV nAb:    %s" % nab,
            "Epitope mapping: %s" % p.epitope_domain]
