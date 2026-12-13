"""The eligibility-gate transcript: why this arm, this allele, for this patient."""

from typing import List

from ..model import Design
from ..parts.immunology import REFERENCES
from ..parts.payloads import PAYLOADS, TARGET
from ..patient.gate import gate_lines
from ..patient.profile import profile_lines

ARM_RULES = [
    "the serology names the autoantigen this payload is built against (antigen-specific "
    "arms only)",
    "the statin has been discontinued, so the antigen is no longer being driven",
    "the patient can present this payload's peptides, where the payload depends on "
    "restriction",
    "the biopsy shows the effector step the arm blocks (shield arm only)",
    "the vector can arrive: anti-capsid serology permits it, for an in-vivo arm",
    "the payload is not one the designer refuses outright",
    "the construct's window contains the region this patient's autoantibody binds",
]

ALLELE_RULES = {
    "identity": [
        "the payload is an antigen, so the patient's own allele is preferred",
        "a readable patient CDS and a matching reference CDS were both supplied",
        "patient and reference translate to the same length",
        "at least one coding difference exists (otherwise the two are the same molecule)",
        "classification does not gate it: an antigen has no function to compromise, so a "
        "difference inside the window is an epitope to carry rather than a risk to exclude",
    ],
    "function": [
        "the payload has to work, so the augmentation rule applies unchanged",
        "a readable patient CDS and a matching reference CDS were both supplied",
        "patient and reference translate to the same length",
        "at least one coding difference exists",
        "no difference falls in a region the payload's rule excludes",
        "every difference carries an explicit benign or likely-benign classification",
    ],
    "none": ["nothing of the patient's goes into a synthetic construct"],
}


def to_gate_report(d: Design, catalytic_start: int = 0) -> str:
    g = d.gate
    title = "Eligibility gate - %s" % d.name
    out: List[str] = [title, "=" * len(title), ""]
    if g is None:
        return "\n".join(out + ["No gate was run for this design.", ""]) + "\n"

    if g.profile is not None:
        out += ["Patient profile as supplied"]
        out += ["  " + line for line in profile_lines(g.profile)] + [""]
    out += gate_lines(g, catalytic_start) + ["", "Decision trail"]
    for level, text in g.findings:
        out.append("  [%s] %s" % (level, text))

    p = PAYLOADS[g.payload]
    out += ["", "Rules applied", "An arm is cleared for a patient only when all of these hold:"]
    out += ["  %d. %s" % (i, r) for i, r in enumerate(ARM_RULES, 1)]
    out += ["", "Allele rule for this payload (%s):" % g.rule]
    out += ["  - %s" % r for r in ALLELE_RULES[g.rule]]
    out += ["", "The two allele rules point in opposite directions on purpose. An antigen is",
            "delivered to be recognised, so the patient's own sequence is the right molecule and an",
            "unclassified difference inside the window is an epitope worth carrying. A protein that",
            "has to work is delivered to function, so an unproven difference is a risk with no",
            "upside and the reference is the right molecule. Collapsing the two into one default",
            "would be wrong for half the catalogue, and wrong without saying so."]

    out += ["", "Payload reference", "  Gene:    %s (%s)" % (p["gene"], p["locus"]),
            "  RefSeq:  %s" % p["refseq"],
            "  CDS:     %s bp / %d aa%s"
            % (format(p["cds"], ","), p["aa"],
               "" if p.get("verified_length") else "  (approximate)")]
    if p.get("epitope"):
        out += ["", "Autoantigen", "  %s, %s bp / %d aa, %s"
                % (TARGET["gene"], format(TARGET["cds"], ","), TARGET["aa"], TARGET["locus"]),
                "  Membrane region about %d-%d; catalytic domain about %d-%d, which is where"
                % (TARGET["membrane"][0], TARGET["membrane"][1],
                   TARGET["catalytic"][0], TARGET["catalytic"][1]),
                "  anti-HMGCR autoantibodies have been reported to bind.",
                "  Active-site residues in the library annotation: %s."
                % ", ".join(str(x) for x in TARGET["active_site"])]

    out += ["", "Sources", "The two published findings this design leans on:"]
    for _key, (_label, full, pmid) in sorted(REFERENCES.items()):
        out.append("  - %s%s" % (full, "  PMID %s" % pmid if pmid else ""))
    out += ["", "An association in the library that carries no citation says so where it appears",
            "rather than borrowing one of these. Each risk allele carries the population its",
            "association was reported in, because an allele without its cohort is not a usable",
            "fact: an association found in one population says nothing about a patient from",
            "another, and a peptide concatemer is a bet on restriction."]

    out += ["", "Region and epitope boundaries in the library are approximate: they route a difference",
            "to the right rule but are no substitute for the RefSeq record or for this patient's own",
            "epitope mapping. Confirm them, or move the catalytic boundary with --catalytic-start,",
            "before any use beyond design.", ""]
    return "\n".join(out) + "\n"
