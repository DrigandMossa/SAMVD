"""Write a runnable example patient set.

The sequences are synthetic: a reference HMGCR-length coding sequence is generated
deterministically and the patient copies carry planted amino-acid changes, one inside the
catalytic-domain window and one outside it, so each branch of the gate can be exercised
without downloading anything.  They are not real human sequences and must never be used as
a reference for a real design.
"""

import os
import random
from typing import List

from ..parts.payloads import PAYLOADS, TARGET
from ..seqops import CODONS

INSIDE_POS = 700          # inside the catalytic window (about 460-888)
OUTSIDE_POS = 120         # in the membrane region, outside every catalogue window


def _codons_for(aa: str) -> List[str]:
    return [c for c, a in CODONS.items() if a == aa] or ["GCT"]


def _make_cds(n_aa: int, seed: int) -> str:
    rnd = random.Random(seed)
    # sorted(), not set() order: iteration order for a set of strings depends on hash
    # randomisation, which differs per process. Without the sort a fixed seed still
    # produced a different reference CDS on every run, so the planted variants the README
    # and classifications.tsv name changed each time --example was called.
    pool = sorted(a for a in set(CODONS.values()) if a != "*")
    out = ["ATG"]
    for _ in range(n_aa - 1):
        out.append(rnd.choice(_codons_for(rnd.choice(pool))))
    out.append("TAA")
    return "".join(out)


def _mutate(cds: str, pos: int, new_aa: str) -> str:
    i = (pos - 1) * 3
    return cds[:i] + _codons_for(new_aa)[0] + cds[i + 3:]


def _aa_at(cds: str, pos: int) -> str:
    return CODONS.get(cds[(pos - 1) * 3:(pos - 1) * 3 + 3], "X")


def _wrap(seq: str) -> str:
    return "\n".join(seq[i:i + 70] for i in range(0, len(seq), 70))


def write_example(outdir: str) -> List[str]:
    os.makedirs(outdir, exist_ok=True)

    hmgcr_ref = _make_cds(TARGET["aa"], seed=17)
    pat_inside = _mutate(hmgcr_ref, INSIDE_POS, "K")
    pat_outside = _mutate(hmgcr_ref, OUTSIDE_POS, "W")
    inside_label = "%s%d%s" % (_aa_at(hmgcr_ref, INSIDE_POS), INSIDE_POS, "K")
    outside_label = "%s%d%s" % (_aa_at(hmgcr_ref, OUTSIDE_POS), OUTSIDE_POS, "W")

    cd59_ref = _make_cds(PAYLOADS["CD59"]["aa"], seed=29)
    cd59_pat = _mutate(cd59_ref, 40, "T")
    cd59_label = "%s40%s" % (_aa_at(cd59_ref, 40), "T")

    files = {
        "hmgcr_reference.fasta":
            ">HMGCR synthetic reference - NOT a real sequence\n%s\n" % _wrap(hmgcr_ref),
        "hmgcr_patient_window.fasta":
            ">HMGCR patient A - one change inside the catalytic window (%s)\n%s\n"
            % (inside_label, _wrap(pat_inside)),
        "hmgcr_patient_outside.fasta":
            ">HMGCR patient B - one change in the membrane region (%s)\n%s\n"
            % (outside_label, _wrap(pat_outside)),
        "cd59_reference.fasta":
            ">CD59 synthetic reference - NOT a real sequence\n%s\n" % _wrap(cd59_ref),
        "cd59_patient.fasta":
            ">CD59 patient - one change (%s)\n%s\n" % (cd59_label, _wrap(cd59_pat)),
        "profile_hmgcr.txt": PROFILE_HMGCR,
        "profile_srp.txt": PROFILE_SRP,
        "profile_seronegative.txt": PROFILE_SERONEGATIVE,
        "classifications.tsv":
            "# variant<TAB>classification: benign, likely-benign, vus, likely-pathogenic, pathogenic\n"
            "%s\tvus\n%s\tbenign\n%s\tbenign\n" % (inside_label, outside_label, cd59_label),
        "bins.tsv":
            "# bin_id<TAB>variant[,variant...]   empty means the reference haplotype\n"
            "BIN-REF\t\nBIN-01\t%s\n" % inside_label,
        "README.txt": _readme(inside_label, outside_label, cd59_label),
    }
    paths = []
    for name, text in files.items():
        p = os.path.join(outdir, name)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        paths.append(p)
    return paths


PROFILE_HMGCR = """# Example profile: anti-HMGCR myopathy, statin stopped, biopsy done.
antibody: anti-HMGCR
titer: 180 CU
ck: 6400
hla-drb1: 11:01,03:01
statin: stopped
biopsy-c5b9: present
aav-nab: 2
epitope-domain: catalytic
note: statin withdrawn 10 weeks before this profile was written
"""

PROFILE_SRP = """# Example profile: the other seropositive necrotizing myopathy.
# Every antigen-specific payload in the catalogue should be refused for this patient.
antibody: anti-SRP
ck: 9100
statin: never
biopsy-c5b9: present
aav-nab: 1
"""

PROFILE_SERONEGATIVE = """# Example profile: seronegative necrotizing myopathy.
# Tolerance and deletion have no target; the shield arm is still available.
antibody: seronegative
ck: 3200
statin: stopped
biopsy-c5b9: present
aav-nab: 3
"""


def _readme(inside: str, outside: str, cd59: str) -> str:
    return """Example patient set for samvd
=============================

SYNTHETIC SEQUENCES.  Generated deterministically to exercise the gate.  They are not real
human sequences: never use them as a reference for a real design.

Planted changes
  %s   inside the catalytic window (about 460-888)  -> carried by the construct
  %s   in the membrane region, outside every window -> reported, not carried
  %s    in CD59, classified benign                   -> patient allele clears the functional rule

Try these, in order

  1. The lead tolerance vector, with the patient's own antigen allele. The change inside
     the window is carried, the active site is destroyed in the emitted sequence:
     samvd --program tolerance --profile profile_hmgcr.txt \\
           --patient hmgcr_patient_window.fasta --reference hmgcr_reference.fasta \\
           --classify classifications.tsv --bins bins.tsv --out out1

  2. The same patient with the change outside every window: no bespoke campaign is needed,
     because a stocked construct carries the same epitopes:
     samvd --program tolerance --profile profile_hmgcr.txt \\
           --patient hmgcr_patient_outside.fasta --reference hmgcr_reference.fasta --gate

  3. Wrong antigen. Anti-SRP serology refuses every antigen-specific payload:
     samvd --program tolerance --profile profile_srp.txt --gate

  4. Seronegative. Tolerance and deletion are refused; the shield arm is not:
     samvd --program tolerance --profile profile_seronegative.txt --gate
     samvd --program shield --profile profile_seronegative.txt \\
           --patient cd59_patient.fasta --reference cd59_reference.fasta \\
           --classify classifications.tsv --payload CD59 --out out4

  5. The payload the designer refuses: a live HMGCR active site aimed at the liver:
     samvd --program tolerance --payload HMGCR-CD-active --profile profile_hmgcr.txt --gate

  6. A peptide payload in a patient typed for the alleles it was selected for, and then the
     same payload with the type removed, which is refused:
     samvd --program tolerance --payload HMGCR-epitope-string \\
           --profile profile_hmgcr.txt --gate
     samvd --program tolerance --payload HMGCR-epitope-string --gate

  7. The recommended two-vector regimen in one run, across two backbones:
     samvd --regimen delete+tolerise --profile profile_hmgcr.txt \\
           --patient hmgcr_patient_window.fasta --reference hmgcr_reference.fasta \\
           --classify classifications.tsv --out out7
""" % (inside, outside, cd59)
