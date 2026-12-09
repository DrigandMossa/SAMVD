"""Dataclasses shared across the profile reader, the gate, the designer and the exports."""

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple


@dataclass
class Profile:
    """What is known about this patient's immune state, as supplied.

    Every field defaults to not-known, and not-known is never read as reassuring: the gate
    treats a missing antibody result the same way it treats a missing classification, which
    is as a reason to stop rather than a reason to proceed.
    """
    antibody: str = "unknown"          # anti-HMGCR / anti-SRP / seronegative / unknown
    titer: Optional[float] = None      # anti-HMGCR titre, assay units as reported
    titer_unit: str = ""
    ck: Optional[float] = None         # creatine kinase, U/L
    hla_drb1: List[str] = field(default_factory=list)
    statin: str = "unknown"            # ongoing / stopped / never / unknown
    biopsy_c5b9: str = "not-done"      # present / absent / not-done
    aav_nab: Optional[float] = None    # neutralising antibody titre, reciprocal dilution
    epitope_domain: str = "unmapped"   # catalytic / membrane / unmapped
    notes: List[str] = field(default_factory=list)

    @property
    def active(self) -> bool:
        from .parts.immunology import CK_ACTIVE
        return self.ck is not None and self.ck >= CK_ACTIVE


@dataclass
class Config:
    program: str = "tolerance"
    payload: str = ""                  # payload key; default comes from the arm
    capsid: str = ""                   # capsid or envelope; default comes from the arm
    promoter: Optional[str] = None
    polya: Optional[str] = None
    kozak: bool = True
    sc: bool = False                   # self-complementary AAV (halves the capacity)
    detarget: List[str] = field(default_factory=list)
    marker: str = "none"               # deletion arm only
    hinge: str = "CD8a hinge/TM"
    costim: str = "4-1BB"
    route: str = ""                    # in-vivo / ex-vivo; default comes from the arm
    patient_seq: str = ""              # patient HMGCR or regulator CDS
    reference_seq: str = ""            # matching reference CDS
    profile: Profile = field(default_factory=Profile)
    classifications: Dict[str, str] = field(default_factory=dict)
    bins: Dict[str, List[str]] = field(default_factory=dict)
    name: str = ""
    basis: str = ""
    overrides: Dict[str, str] = field(default_factory=dict)


@dataclass
class Variant:
    """One amino-acid difference between the patient CDS and the reference CDS."""
    pos: int                           # 1-based residue position in the reference protein
    ref_aa: str
    alt_aa: str
    region: str
    classification: str = "unclassified"
    known: str = ""                    # note if the position is on the watch list

    @property
    def label(self) -> str:
        return "%s%d%s" % (self.ref_aa, self.pos, self.alt_aa)


@dataclass
class Gate:
    """The eligibility decision: is this arm right for this patient, and whose sequence."""
    payload: str
    gene: str
    allele: str                        # patient / reference / n-a
    rule: str                          # identity / function / none
    tier: str                          # antigen-specific / antigen-agnostic / blocked
    bin_id: str = ""
    variants: List[Variant] = field(default_factory=list)
    epitope: List[Variant] = field(default_factory=list)
    findings: List[Tuple[str, str]] = field(default_factory=list)
    cleared: bool = True               # whether this arm is appropriate for this patient
    profile: Optional["Profile"] = None   # the profile the decision was made against

    @property
    def used_patient(self) -> bool:
        return self.allele == "patient"


@dataclass
class Recommendation:
    """One suggested design, with the reason it is suggested and the reason it is ranked
    where it is.  Follows CVD's recommendation idiom: a rule-based design suggestion, never
    a prediction of response and never a treatment recommendation.
    """
    arm: str
    payload: str
    title: str
    reason: str                        # what it does, and why here, in plain language
    status: str                        # recommended / possible / blocked
    limits: str = ""                   # what this design will not do
    blockers: List[str] = field(default_factory=list)   # why not, if blocked
    unblock: List[str] = field(default_factory=list)     # what would change the answer
    gate: Optional[Gate] = None
    score: float = 0.0


@dataclass
class Feature:
    id: str
    name: str
    kind: str
    length: int
    seq: Optional[str] = None
    in_cassette: bool = False
    custom: bool = False
    start: int = 0
    end: int = 0


@dataclass
class Design:
    name: str
    program: str
    payload: str
    capsid: str
    backbone: str
    features: List[Feature]
    seq: str
    messages: List[Tuple[str, str]]    # (level, text); level: error / warn / info
    gate: Optional[Gate] = None
    basis: str = ""

    @property
    def total(self) -> int:
        return len(self.seq)
