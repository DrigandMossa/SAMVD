"""Amino-acid level comparison of a patient CDS against a reference CDS.

Only coding differences matter.  A synonymous change produces no new peptide, so matching
the patient's codons buys nothing immunologically and costs the cassette its codon
optimisation; samvd therefore compares translations rather than nucleotides and reports the
synonymous count for information only.

Positions are numbered in the full-length protein, not in the fragment a payload carries.
An antigen payload is a window onto HMGCR, and a variant has to be placed on the whole
protein before anyone can say whether that window contains it.
"""

from typing import Dict, List, Tuple

from ..model import Variant
from ..parts.payloads import PAYLOADS, TARGET, region_of
from ..seqops import CODONS, translate


def expected_aa(payload: str) -> int:
    """How long the reference protein for this payload's input should be.

    For an antigen payload the input is the whole autoantigen, whatever fragment of it the
    construct ends up carrying; for a functional payload it is the protein itself.
    """
    p = PAYLOADS[payload]
    return TARGET["aa"] if p["allele_rule"] == "identity" else p["aa"]


def expected_refseq(payload: str) -> str:
    p = PAYLOADS[payload]
    return TARGET["refseq"] if p["allele_rule"] == "identity" else p["refseq"]


def input_gene(payload: str) -> str:
    p = PAYLOADS[payload]
    return TARGET["gene"] if p["allele_rule"] == "identity" else p["gene"]


def call_variants(patient: str, reference: str, payload: str,
                  classifications: Dict[str, str], catalytic_start: int = 0
                  ) -> Tuple[List[Variant], List[Tuple[str, str]]]:
    """Return (variants, findings).  An empty variant list means the proteins match."""
    findings: List[Tuple[str, str]] = []
    p_prot, r_prot = translate(patient), translate(reference)
    watch = PAYLOADS[payload].get("watch", {})
    gene = input_gene(payload)

    if not p_prot or not r_prot:
        findings.append(("error", "Could not translate the patient or reference %s CDS." % gene))
        return [], findings

    expected = expected_aa(payload)
    if len(r_prot) != expected:
        findings.append(("warn", "Reference %s translates to %d residues; %d is expected. Check that "
                         "the reference is the right transcript (%s)."
                         % (gene, len(r_prot), expected, expected_refseq(payload))))

    if len(p_prot) != len(r_prot):
        findings.append(("error", "Patient %s protein is %d residues and the reference is %d. A length "
                         "difference means an indel, a frameshift or a different isoform, and samvd "
                         "will not align across it." % (gene, len(p_prot), len(r_prot))))
        return [], findings

    variants: List[Variant] = []
    for i, (r_aa, p_aa) in enumerate(zip(r_prot, p_prot), start=1):
        if r_aa == p_aa:
            continue
        if "X" in (r_aa, p_aa):
            findings.append(("warn", "Residue %d could not be read (N in a codon); treated as a "
                             "difference." % i))
        v = Variant(pos=i, ref_aa=r_aa, alt_aa=p_aa,
                    region=region_of(payload, i, catalytic_start))
        v.classification = classifications.get(v.label, "unclassified")
        if i in watch:
            v.known = watch[i]
        variants.append(v)

    syn = 0
    for i in range(0, min(len(patient), len(reference)) - 2, 3):
        pc, rc = patient[i:i + 3], reference[i:i + 3]
        if pc != rc and CODONS.get(pc) == CODONS.get(rc) and "N" not in pc + rc:
            syn += 1
    if syn:
        findings.append(("info", "%d codon(s) differ without changing the protein. Synonymous changes "
                         "create no new peptide, so they are not matched: the cassette keeps its "
                         "codon optimisation." % syn))
    return variants, findings


def summarise(variants: List[Variant]) -> str:
    return ", ".join("%s [%s/%s]" % (v.label, v.region, v.classification) for v in variants) or "none"
