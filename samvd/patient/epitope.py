"""Does the payload's window contain the antigen this patient's immune system is reading?

An antigen payload carries a fragment of HMGCR, not the whole protein, and both arms that
use one depend on the fragment being the right one.  A tolerogen re-educates T cells against
the peptides it contains and no others.  A chimeric autoantibody receptor is found by a B
cell only if the surface it displays is the surface that B cell's immunoglobulin binds.  So
two questions have to be answered against this patient and not against the cohort:

  1. Which domain does this patient's autoantibody bind?  Reported epitopes cluster in the
     catalytic domain, which is why the catalogue's windows are drawn there, but "most
     patients" is a property of a cohort and the vector is for one person.
  2. Do any of this patient's own coding differences fall inside that window?  Here the
     consequence runs opposite to an augmentation design: a private epitope inside the
     window is a reason to use the patient's own sequence, because a tolerogen built from
     the reference would leave exactly that epitope untouched - and an untouched epitope is
     an intact instruction.
"""

from typing import Dict, List, Optional, Tuple

from ..model import Variant
from ..parts.payloads import PAYLOADS, TARGET, epitope_window
from ..seqops import translate

DOMAIN_RANGES = {"catalytic": TARGET["catalytic"], "membrane": TARGET["membrane"]}

# Why a membrane-region epitope is the wrong answer, stated once per arm, because the
# reason is not the same in each.  A rule given once reads as if it only applies to the
# first arm, and the receptor arm puts HMGCR on the cell surface on purpose.
MEMBRANE_RULE_BY_ARM = {
    "tolerance": "The tolerogen re-educates T cells against the peptides it contains and "
                 "no others, so a payload drawn from the catalytic domain leaves a "
                 "membrane-region epitope untouched, and an untouched epitope is an "
                 "intact instruction. The membrane region is also a sterol-sensing "
                 "transmembrane stretch: expressed as a soluble tolerogen it is the part "
                 "of the protein least likely to fold or be processed as the native "
                 "antigen, which is a second reason not to swap it in.",
    "deletion": "This arm displays HMGCR on the T cell's own surface on purpose, so the "
                "same region is the wrong choice here for a different reason: the "
                "receptor is found only by a B cell whose immunoglobulin binds the "
                "surface it shows. A displayed domain that this patient's autoantibody "
                "does not bind produces an engineered cell that kills nothing, and "
                "putting a transmembrane sterol-sensing region into a receptor "
                "ectodomain is a folding problem on top of that.",
    "shield": "This arm carries no HMGCR at all, so epitope mapping does not constrain "
              "it. That is also why it is the only arm available in seronegative disease.",
}


def membrane_rule(arm: str) -> str:
    """The reason a membrane-region epitope is wrong for this particular arm."""
    return MEMBRANE_RULE_BY_ARM.get(arm, "")


def check_mapping(payload: str, epitope_domain: str, catalytic_start: int = 0
                  ) -> Tuple[bool, List[Tuple[str, str]]]:
    """Compare this patient's mapped epitope domain with the payload's window."""
    findings: List[Tuple[str, str]] = []
    window = epitope_window(payload, catalytic_start)
    if not window:
        return True, findings
    lo, hi = window
    name = PAYLOADS[payload].get("epitope_name", "window")

    if epitope_domain == "unmapped":
        findings.append(("warn", "This patient's autoantibody has not been epitope-mapped, so the "
                         "payload's %s (residues %d-%d) is assumed to contain the epitope on the "
                         "strength of where reported epitopes cluster. That assumption is the design, "
                         "and a domain-level immunoblot against the membrane region and the catalytic "
                         "domain settles it cheaply. Map it before manufacturing, not after."
                         % (name, lo, hi)))
        return True, findings

    d_lo, d_hi = DOMAIN_RANGES[epitope_domain]
    if d_lo >= lo and d_hi <= hi:
        findings.append(("info", "Patient's autoantibody maps to the %s region (residues %d-%d), which "
                         "lies inside the payload's %s (%d-%d)."
                         % (epitope_domain, d_lo, d_hi, name, lo, hi)))
        return True, findings

    arm = PAYLOADS[payload]["arm"]
    findings.append(("error", "Patient's autoantibody maps to the %s region (residues %d-%d) and the "
                     "payload's %s covers residues %d-%d, so the construct does not contain the "
                     "epitope this patient's immune system is reading. Build the construct against "
                     "the mapped region instead. For the %s arm: %s"
                     % (epitope_domain, d_lo, d_hi, name, lo, hi, arm, membrane_rule(arm))))
    return False, findings


def split_variants(payload: str, variants: List[Variant], catalytic_start: int = 0
                   ) -> Tuple[List[Variant], List[Variant]]:
    """(inside the payload's window, outside it)."""
    window = epitope_window(payload, catalytic_start)
    if not window:
        return [], list(variants)
    lo, hi = window
    inside = [v for v in variants if lo <= v.pos <= hi]
    return inside, [v for v in variants if v not in inside]


def coverage_findings(payload: str, inside: List[Variant], outside: List[Variant],
                      using_patient: bool) -> List[Tuple[str, str]]:
    """What the window's contents mean, given which allele is actually going in."""
    out: List[Tuple[str, str]] = []
    name = PAYLOADS[payload].get("epitope_name", "window")
    if inside and using_patient:
        out.append(("info", "%d of this patient's coding difference(s) fall inside the %s (%s) and are "
                    "carried by the construct, because the patient's own allele is being used. This is "
                    "what the identity rule is for: the antigen delivered is the antigen present."
                    % (len(inside), name, ", ".join(v.label for v in inside))))
    elif inside:
        out.append(("error", "%d of this patient's coding difference(s) fall inside the %s (%s) and the "
                    "construct is being built from the reference allele, so those epitopes are absent "
                    "from it. Whatever the construct achieves, it will not address the peptides that "
                    "differ. Supply a readable patient CDS, or accept that the private epitopes are "
                    "out of scope and record that decision."
                    % (len(inside), name, ", ".join(v.label for v in inside))))
    if outside:
        out.append(("info", "%d coding difference(s) lie outside the %s, so this payload's window does "
                    "not reach them: %s. They are still weighed when suggesting an alternative "
                    "payload, because another window may contain them."
                    % (len(outside), name, ", ".join(v.label for v in outside))))
    return out


def alternative_payloads(payload: str, epitope_domain: str,
                         catalytic_start: int = 0) -> List[str]:
    """Payloads in the same arm whose window does contain this patient's mapped domain."""
    if epitope_domain == "unmapped":
        return []
    arm = PAYLOADS[payload]["arm"]
    d_lo, d_hi = DOMAIN_RANGES[epitope_domain]
    out = []
    for key, p in PAYLOADS.items():
        if key == payload or p["arm"] != arm:
            continue
        window = epitope_window(key, catalytic_start)
        if window and window[0] <= d_lo and window[1] >= d_hi:
            out.append(key)
    return out


def verify_dead_site(patient_cds: str, reference_cds: str) -> List[Tuple[str, str]]:
    """Report whether the patient's own allele already differs at an active-site residue.

    This is not a safety check on the payload - the dead payload's active site is destroyed
    deliberately, downstream of anything here.  It is a note that the substitution the
    construct makes may already be made, or may be made at a residue this patient's protein
    does not have, in which case the construct's numbering needs rechecking against their
    sequence rather than against the RefSeq.
    """
    out: List[Tuple[str, str]] = []
    if not patient_cds or not reference_cds:
        return out
    p_prot, r_prot = translate(patient_cds), translate(reference_cds)
    if len(p_prot) != len(r_prot):
        return out
    for pos in TARGET["active_site"]:
        if pos <= len(p_prot) and p_prot[pos - 1] != r_prot[pos - 1]:
            out.append(("warn", "Residue %d is an active-site residue in the library's annotation and "
                        "this patient's allele differs there (%s%d%s). Confirm the inactivating "
                        "substitution against the patient's own sequence: a dead-site construct "
                        "numbered on the reference may not land where intended."
                        % (pos, r_prot[pos - 1], pos, p_prot[pos - 1])))
    return out


def window_of(payload: str, catalytic_start: int = 0) -> Optional[Tuple[int, int]]:
    return epitope_window(payload, catalytic_start)


def classification_note(inside: List[Variant], classifications: Dict[str, str]) -> List[Tuple[str, str]]:
    """Why variant classification is read differently for an antigen than for a protein.

    In an augmentation design an unclassified variant blocks the patient allele, because an
    unproven variant in a protein that has to work is a risk with no upside.  An antigen has
    no function to lose, so the same variant carries no such risk - and excluding it would
    discard the epitope it creates.  The classifications are still read and reported, so a
    pathogenic call on an HMGCR variant is visible to whoever reads the gate, but they do not
    decide the allele here.
    """
    if not inside:
        return []
    called = [v for v in inside if v.classification != "unclassified"]
    if not called:
        return [("info", "The differences inside the window are unclassified. For an antigen payload "
                 "that does not block the patient allele: the construct is built to be recognised, not "
                 "to work, so there is no function for an unproven variant to compromise.")]
    return [("info", "Classifications supplied for differences inside the window: %s. They are recorded "
             "rather than acted on, because an antigen payload has no function for a variant to "
             "impair; the functional payloads in the shield arm are where a classification decides "
             "the allele." % ", ".join("%s %s" % (v.label, v.classification) for v in called))]
