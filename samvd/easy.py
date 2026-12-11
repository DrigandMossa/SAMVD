"""What the point-and-click window asks, and what it does with the answers.

samvd_easy.py imports tkinter at module scope, so on a machine without tkinter nothing in
that file is importable and nothing in it is testable - and it is the entry point written
for people least able to diagnose a failure. So everything in it that can be wrong lives
here instead, where the test suite reaches it with no display and no tkinter:

  * the questions, their options, and the value each option stores
  * turning those answers into a Profile, including the two free-text fields
  * the wording a lay reader sees for a number they typed

The window keeps only widgets.  The same split as gui/state.py against gui/app.py, for the
same reason.

The option values here must be ones the profile reader accepts, or the window would collect
an answer the gate then rejects - and a window cannot explain a parser error. A test asserts
every value against the reader's own vocabulary rather than trusting this file.
"""

from typing import Dict, List, Optional

from .advise import basis_text
from .model import Profile
from .parts.immunology import CK_ACTIVE
from .patient.profile import normalise_allele

#: Asked in this order.  `key` is a Profile field; each option's first item is the value
#: stored, which must be one the profile reader accepts.
QUESTIONS: List[dict] = [
    dict(key="antibody",
         title="Which antibody was found in your blood?",
         help="One blood test decides more here than anything else. It identifies what the "
              "immune system is actually targeting, and two of the three approaches are "
              "built to address one specific target.",
         options=[
             ("anti-HMGCR", "Anti-HMGCR",
              "The antibody that defines statin-associated autoimmune myopathy. All three "
              "approaches are available to consider."),
             ("anti-SRP", "Anti-SRP",
              "A different antibody, in a related but separate muscle disease. It points at "
              "a different target protein, so the designs here do not fit."),
             ("seronegative", "Neither was found",
              "Muscle damage of this kind with neither antibody. Two of the three "
              "approaches need a known target, so only muscle protection applies."),
             ("unknown", "I don't know, or I haven't been tested",
              "Then the two target-specific approaches are held back rather than guessed "
              "at. This is the most useful missing piece, and it is an ordinary blood "
              "test."),
         ]),
    dict(key="statin",
         title="Are you still taking a statin?",
         help="Statins raise the amount of HMGCR in muscle, and HMGCR is the protein being "
              "attacked - so taking one keeps raising the target. These designs assume it "
              "has already been stopped.\n\n"
              "This program will never tell you to stop or start a medication. That is a "
              "decision for you and your doctor, who knows your heart and cholesterol "
              "history as this program does not.",
         options=[
             ("stopped", "No - it has been stopped",
              "The original trigger has been removed, which is what these designs assume."),
             ("never", "I have never taken one",
              "This disease does occur without any statin exposure. The designs are "
              "unchanged; there is simply nothing to withdraw."),
             ("ongoing", "Yes - I am still taking one",
              "The target-specific designs are held back while that continues. Again: this "
              "is not a suggestion to stop. It is something to raise with your doctor."),
             ("unknown", "I'm not sure",
              "It matters, because it decides whether the target is still being pushed "
              "upward."),
         ]),
    dict(key="biopsy_c5b9",
         title="Did your muscle biopsy mention complement, or C5b-9, on the fibre surface?",
         help="Complement is the part of the immune system that finishes the damage to a "
              "muscle fibre. One of the three approaches is a brake on exactly that step, "
              "so whether it was seen decides whether that approach has anything to "
              "block.\n\n"
              "This is a specific stain and it is not always done. It is usually written in "
              "the pathology report. If you do not have the report to hand, the last answer "
              "is the honest one.",
         options=[
             ("present", "Yes - it was present",
              "The step the muscle-protection approach blocks is confirmed in your case."),
             ("absent", "No - it was looked for and not found",
              "Then the damage may work another way here, and a brake on complement would "
              "have nothing to brake."),
             ("not-done", "The report doesn't say, or I don't know",
              "Then muscle protection rests on an assumption, and the result will say so. "
              "The stain can often be done on the sample already taken."),
         ]),
]

#: What the simple window deliberately does not ask, and why.  Listed rather than left
#: implicit so the gap cannot grow quietly, and so a reader can see what the full tool adds.
NOT_IN_EASY = (
    "epitope-domain: a laboratory mapping test almost nobody has had at this stage; left "
    "as not known, and flagged in the result",
    "aav-nab: an anti-AAV screening blood test, same reason",
    "antibody titre: changes no design decision, only the monitoring baseline",
    "variant classifications and haplotype bins: a laboratory's judgement on a sequence "
    "difference, not something a patient would hold",
    "every catalogue choice - capsid, promoter, payload variant, regimens: the window takes "
    "the arm's defaults",
)

#: The detargeting each arm's cassette needs; the window never asks and always applies it.
EASY_DETARGET = {"tolerance": ["miR-142x4"], "shield": ["miR-122x2"], "deletion": []}


def parse_ck(raw: str) -> Optional[float]:
    """A typed CK level, or None for "I don't have it".

    Raises ValueError with wording a lay reader can act on - the window shows it verbatim,
    so it must not mention parsing, fields or types.
    """
    raw = (raw or "").strip().replace(",", "")
    if not raw:
        return None
    try:
        return float(raw.split()[0])
    except (ValueError, IndexError):
        raise ValueError(
            "That did not look like a number.\n\nType just the number, for example 6400. Or "
            "leave the box empty if you do not have the result - that is a normal answer, "
            "and the result will say what it changed.")


def parse_hla(raw: str) -> List[str]:
    """Typed HLA-DRB1 alleles, normalised.  Empty is normal and means "not tested"."""
    raw = (raw or "").strip()
    if not raw:
        return []
    return [normalise_allele(a) for a in raw.replace(";", ",").split(",") if a.strip()]


def describe_ck(value: Optional[float]) -> str:
    """How the window describes a CK level back to the person who typed it."""
    if value is None:
        return ("No level given. The result will still rank the three approaches, and will "
                "say that this was the cheapest missing piece.")
    if value >= CK_ACTIVE:
        return ("%g U/L. This program treats that as active: muscle is breaking down now, "
                "so the approaches that act within weeks are ranked first." % value)
    return ("%g U/L. This program treats that as relatively quiet, which is the situation "
            "where the slowest but longest-lasting approach makes most sense." % value)


def build_profile(answers: Dict[str, str], ck: Optional[float] = None,
                  hla: Optional[List[str]] = None) -> Profile:
    """Turn the window's collected answers into a Profile.

    An unknown question key is rejected rather than ignored: a typo in a key would otherwise
    leave that field at its default, and every default here means "not known", which the
    gate treats as a reason to stop. A window that silently stopped collecting one of its
    own answers would look exactly like one that collected it.
    """
    allowed = {q["key"] for q in QUESTIONS}
    unknown = sorted(set(answers) - allowed)
    if unknown:
        raise ValueError("Unknown question key(s): %s" % ", ".join(unknown))

    profile = Profile(ck=ck, hla_drb1=list(hla or []), epitope_domain="unmapped")
    for q in QUESTIONS:
        values = [v for v, _label, _blurb in q["options"]]
        value = answers.get(q["key"], values[-1])
        if value not in values:
            raise ValueError("%r is not an answer offered for %r." % (value, q["key"]))
        setattr(profile, q["key"], value)
    return profile


def build_and_save(rec, cfg, outdir: str) -> List[str]:
    """Build the design for a recommendation and write its files.  Returns the paths.

    Lives here rather than in the window for the same reason as everything else in this
    module: it is the step that mutates a Config and then writes to someone's disk, and in
    the window it would be unreachable by any test.
    """
    from .design.builder import build_design
    from .export.files import write_outputs

    cfg.program, cfg.payload = rec.arm, rec.payload
    # The window asks no catalogue questions, so the arm's own defaults are used rather
    # than whatever a previous build left behind on the Config.
    cfg.capsid, cfg.promoter = "", None
    cfg.detarget = EASY_DETARGET[rec.arm]
    cfg.basis = basis_text(rec, cfg)
    return write_outputs(build_design(cfg), outdir)


def default_answers() -> Dict[str, str]:
    """Every question on its safest answer, which is the last option: "I don't know".

    The window starts here on purpose. Each of these means not known, so a person who
    clicks through without reading gets both target-specific arms held back rather than
    cleared - the failure that costs nothing instead of the one that misleads.
    """
    return {q["key"]: q["options"][-1][0] for q in QUESTIONS}
