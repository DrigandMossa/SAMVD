"""Rank every arm for one patient and say why, in plain language.

CVD's idiom: rule-based design suggestions with the reason attached, never predictions of
response.  This module adds the part SAMVD's command line leaves to the user - choosing
which arm to design - and the part a patient-facing walkthrough cannot do without, which is
the reason.

Three things this module is careful about, because a friendly tool is the easiest place to
lose them:

  1. A sequence file cannot choose an arm.  The arms are chosen by serology, disease
     activity and biopsy; the sequence decides only whose allele goes inside the payload.
     `what_the_sequence_decides` says so in as many words, because a tool that accepts a
     FASTA and prints a therapy implies the opposite.
  2. A blocked arm is more useful with its exit named.  Every blocker carries what would
     change the answer - a serology repeat, a biopsy stain, an HLA type - because for
     someone reading their own result that is the only actionable half.
  3. Nothing here advises stopping a statin.  Continued statin exposure blocks the
     antigen-specific arms, so the designer needs it stopped; but whether a particular
     person stops a particular drug is a decision with their own clinician, and this module
     describes the design precondition without ever recommending the act.
"""

from typing import List, Optional, Tuple

from .model import Config, Recommendation
from .parts.immunology import ANTIBODIES, CK_ACTIVE, CK_VERY_HIGH, IGG_HALF_LIFE_DAYS
from .parts.payloads import PAYLOADS, TARGET
from .parts.programs import PROGRAMS, REGIMENS
from .patient.variants import expected_aa
from .seqops import translate

# What each arm does, in one sentence a non-specialist can read.
PLAIN = {
    "tolerance": "Teaches the immune system to stop treating HMGCR as a threat, by showing "
                 "it the same protein in the liver, where the immune system learns to "
                 "tolerate things rather than attack them.",
    "deletion": "Removes the specific immune cells that are making the antibody against "
                "HMGCR, using your own T cells re-engineered to recognise just those cells "
                "and leave the rest of your immune system alone.",
    "shield": "Puts a brake on the sarcolemma - the muscle fibre's outer membrane - so the "
              "part of the immune system that actually does the damage to the fibre cannot "
              "finish the job.",
}

# What each arm will not do.  Stated with the recommendation, not after it.
LIMITS = {
    "tolerance": "It works on the immune system's memory, not on the antibody already in "
                 "your blood, which takes about %d days to clear on its own. So it does "
                 "nothing for weakness this month, and it is the slowest of the three."
                 % IGG_HALF_LIFE_DAYS,
    "deletion": "It removes the cells making the antibody, not the antibody itself, so "
                "levels fall over weeks rather than days. It also needs a manufacturing "
                "run on your own cells, which takes time and a specialist centre.",
    "shield": "It changes nothing about the immune attack: the antibody keeps being made "
              "and keeps landing on your muscle. It protects the fibre from the "
              "consequences. Muscle enzyme levels and strength can improve; antibody "
              "levels will not, and should not be used to judge it.",
}


# Plain-language versions of the gate's warnings, keyed on a distinctive phrase of each.
# The gate writes for someone who knows what a haplotype and a release panel are; the
# walkthrough is read by someone who may not, and a caveat nobody can parse is a caveat
# that was not delivered. Anything without an entry here is shown in the gate's own words,
# which is the safe direction to fail: unhelpfully technical rather than quietly dropped.
PLAIN_WARNINGS = [
    ("matches no qualified bin and carries",
     "Your copy of the gene differs from the standard one inside the region this design "
     "targets, so the construct would have to be made specifically for you rather than "
     "taken off a shelf - a slower and more expensive route, though the design itself is no "
     "different."),
    ("matches no qualified bin, so this routes",
     "Your copy of the gene differs from the standard one, so using yours would mean a "
     "construct made specifically for you. For this particular design the standard version "
     "is a legitimate choice and the faster one."),
    ("has not been epitope-mapped",
     "Nobody has tested which part of the HMGCR protein your antibody actually grabs onto. "
     "This design assumes it is the part most people's antibodies target, which is a fair "
     "assumption but still an assumption. A laboratory test settles it, and it is worth "
     "doing before anything is manufactured rather than after."),
    ("No anti-AAV neutralising antibody titre",
     "Most of these designs are delivered by a harmless virus shell called AAV. Many adults "
     "already have antibodies against it from ordinary past exposure, and those antibodies "
     "can neutralise the dose completely. A simple blood test checks this. The cell-based "
     "design does not use AAV at all, so it is unaffected."),
    ("No complement immunohistochemistry on record",
     "Your biopsy report does not mention the specific stain that shows complement on the "
     "muscle fibre surface. This design is built to block exactly that, so it rests on a "
     "finding nobody has confirmed in your case. The stain can often be done on the biopsy "
     "sample already taken."),
    ("Statin status not supplied",
     "Whether a statin is still being taken was not answered, and it matters: it decides "
     "whether the protein being attacked is still being pushed upward. This is a fact the "
     "design needs, not a suggestion about your medication."),
    ("No creatine kinase supplied",
     "No muscle enzyme level was given. It is the cheapest measure of whether the disease "
     "is damaging muscle right now, and that is what decides whether a slow approach is "
     "sensible or whether something faster is needed first."),
    ("Tolerance acts on the repertoire",
     "This approach works on the immune system's memory rather than on the antibody already "
     "circulating, which takes about three weeks to clear on its own. So it does nothing "
     "quickly, and on its own it suits someone whose disease is already controlled rather "
     "than someone losing strength now."),
    ("real gap rather than a neutral default",
     "No sequence of your own was usable, so the construct would be built from the standard "
     "reference version of the gene. For a design whose whole purpose is to be recognised "
     "by your immune system, any difference in your own copy would simply be missed - and "
     "without the sequence there is no way to know whether there is one."),
    ("is not specific enough",
     "The HLA type given was not detailed enough to use. Two numbers are needed, as in "
     "11:01, because types that share the first number can behave differently."),
    ("times the pre-dose baseline",
     "This approach is meant to teach the immune system to leave the enzyme alone, and it "
     "can do the opposite: the antibody level can go up instead of down. So the antibody "
     "would be measured before the dose and then over the following year, in the same "
     "laboratory test, and a level that doubles and stays up means this approach has gone "
     "the wrong way rather than simply not worked yet."),
    ("Titre not falling by week 12",
     "If the antibody level has not started falling three months after the cells are "
     "given, with the antibody-making cells cleared, that points to long-lived cells in "
     "the bone marrow that this treatment cannot reach, rather than to a treatment that "
     "was made or given badly."),
    ("Creatine kinase and strength not improving",
     "This approach protects the muscle fibre and leaves the antibody alone, so the muscle "
     "enzyme level and your strength are what say whether it is working. If those are not "
     "improving while it is switched on, it is not working, and the antibody level says "
     "nothing about it either way."),
    ("cannot be stopped",
     "This one cannot be taken back. It is a single dose that settles in the liver and "
     "changes what the immune system has learnt, which is the point of it, but an effect "
     "that outlasts the dose also cannot be withdrawn if it turns out to be unwanted. The "
     "same dose cannot be given twice either, because the body makes antibodies to the "
     "delivery shell."),
    ("cannot be undone",
     "This one cannot be taken back. The immune cells that make the antibody are removed "
     "for good, and the engineered cells that remove them stay and multiply. If the target "
     "turns out to be the wrong one, there is nothing to switch off."),
    ("Antigen availability is not addressed",
     "None of the three approaches lowers the amount of the enzyme in the muscle itself, "
     "and muscle that is repairing makes more of it, so the damage keeps feeding the thing "
     "that causes the damage. Stopping the statin removes the first push and not that "
     "loop. This is the one part of the problem the design leaves running, and it is worth "
     "knowing that."),
]


def plain_warning(text: str) -> str:
    """The plain-language form of a gate warning, or the original if there is none."""
    for key, plain in PLAIN_WARNINGS:
        if key.lower() in text.lower():
            return plain
    return text


# The three arms compared on the four things a reader actually wants compared, in the
# order they tend to ask. Kept here rather than in the window so it is covered by tests and
# so the window and the walkthrough cannot drift apart on it.
AT_A_GLANCE = {
    "tolerance": dict(
        speed="Slow. Months before anything measurable changes.",
        lasting="Potentially the most lasting of the three, because it changes what the "
                "immune system has learnt rather than blocking what it does.",
        reach="Touches only the immune cells that react to HMGCR. The rest of your immune "
              "system is left alone, so it is not immune suppression.",
        how="A single infusion into a vein. The gene goes to the liver and stays there."),
    "deletion": dict(
        speed="Weeks. Antibody levels fall as the existing antibody clears.",
        lasting="Long, though the antibody can return if the immune system produces new "
                "cells that make it.",
        reach="Removes one specific group of immune cells - the ones making this antibody - "
              "and leaves the rest of your defences intact.",
        how="Your own T cells are collected, modified in a laboratory over several weeks, "
            "and returned to you. A specialist centre, not an outpatient visit."),
    "shield": dict(
        speed="The fastest of the three. Weeks.",
        lasting="Lasts as long as the delivered gene keeps working in the muscle. It does "
                "not change the immune attack, so it does not build on itself.",
        reach="Does not touch your immune system at all. It protects the muscle fibre from "
              "the damage instead of preventing the attack.",
        how="A single infusion into a vein, aimed at skeletal muscle."),
}


def what_the_sequence_decides(gene: str, found: bool) -> str:
    """The honest answer to "what does my sequence file tell you?"."""
    if not found:
        return ("No usable gene was read from the file, so every design below would be "
                "built from the reference version of the gene rather than yours.")
    if gene == TARGET["gene"]:
        return ("Your %s sequence decides one thing, and it is worth having: whether the "
                "construct is built from your copy of the gene or from the standard "
                "reference copy. Two of the three arms deliver %s itself as the thing your "
                "immune system is meant to recognise, so if your copy differs anywhere in "
                "the region those arms target, your copy is the right one to use - a "
                "construct built from the reference would simply miss that difference.\n\n"
                "What it does not decide is which arm suits you. That is settled by your "
                "antibody result, how active the disease is now, and what the muscle biopsy "
                "shows - none of which is in a sequence file." % (gene, gene))
    return ("Your %s sequence is read for the shield arm, where %s is the protein being "
            "delivered and has to work properly. There the rule runs the other way round: "
            "your own version is used only if any difference in it has been checked and "
            "called harmless, because a protein that half-works protects nothing.\n\n"
            "It does not decide which arm suits you. That is settled by your antibody "
            "result, your disease activity and your biopsy." % (gene, gene))


def identify_gene(cds: str, header: str = "") -> Tuple[str, str]:
    """Work out which gene a coding sequence is, by protein length and then by header.

    Returns (gene, note).  Length first because it is a property of the sequence; the header
    is whatever someone typed and is used only to break a tie or to explain a miss.
    """
    protein = translate(cds)
    n = len(protein)
    by_length = {}
    for key, p in PAYLOADS.items():
        gene = TARGET["gene"] if p["allele_rule"] == "identity" else p["gene"]
        if p["allele_rule"] == "none":
            continue
        by_length.setdefault(expected_aa(key), gene)
    if n in by_length:
        gene = by_length[n]
        return gene, ("%d amino acids, which matches %s." % (n, gene))

    lowered = (header or "").lower()
    for gene in sorted(set(by_length.values())):
        if gene.lower() in lowered:
            return gene, ("The length (%d amino acids) does not match %s, which should be "
                          "%d, but the description line names it. Check that this is the "
                          "whole coding sequence and the right transcript before relying on "
                          "it." % (n, gene,
                                   next(k for k, v in by_length.items() if v == gene)))
    return "", ("%d amino acids, which matches none of the genes this tool knows: %s. It may "
                "be a different gene, a fragment, or a transcript with a different length."
                % (n, ", ".join("%s %d" % (v, k) for k, v in sorted(by_length.items()))))


def _activity(cfg: Config) -> str:
    """How active the disease is, which is what decides the ordering."""
    ck = cfg.profile.ck
    if ck is None:
        return "unknown"
    if ck >= CK_VERY_HIGH:
        return "very-active"
    if ck >= CK_ACTIVE:
        return "active"
    return "quiet"


def _why_here(arm: str, cfg: Config, activity: str) -> str:
    """Why this arm sits where it does for this patient, citing their own answers."""
    ck = cfg.profile.ck
    ck_text = ("a creatine kinase of %g U/L" % ck) if ck is not None else "no enzyme level on file"

    if activity in ("active", "very-active"):
        if arm == "tolerance":
            return ("Ranked below the faster arms here because %s says muscle is breaking "
                    "down now, and this arm cannot reach that. It is the one worth pairing "
                    "with a faster arm rather than using alone." % ck_text)
        if arm == "deletion":
            return ("Ranked high because %s means the antibody is still being produced and "
                    "is doing damage, and this arm goes after the cells producing it."
                    % ck_text)
        return ("Ranked highest because %s means fibres are being destroyed now, and this "
                "is the only arm that protects a fibre without waiting for the immune "
                "system to change." % ck_text)
    if activity == "quiet":
        if arm == "tolerance":
            return ("Ranked first because %s suggests the disease is not destroying muscle "
                    "at this moment, which is exactly the situation where the slowest and "
                    "most durable arm makes most sense." % ck_text)
        if arm == "deletion":
            return ("Ranked below tolerance because %s suggests the disease is relatively "
                    "quiet, and this arm means a cell-manufacturing campaign and a deeper "
                    "intervention than the situation currently calls for." % ck_text)
        return ("Ranked last of the cleared arms because %s suggests fibres are not "
                "currently being destroyed, so there is less for a fibre-level brake to "
                "protect." % ck_text)
    return ("Ranked without knowing how active the disease is, because %s. An enzyme level "
            "is the cheapest thing that would change this ordering: it decides whether a "
            "slow arm is sensible or whether something faster is needed first." % ck_text)


ARM_ORDER = {"active": ["shield", "deletion", "tolerance"],
             "very-active": ["shield", "deletion", "tolerance"],
             "quiet": ["tolerance", "deletion", "shield"],
             "unknown": ["tolerance", "shield", "deletion"]}


def _unblock(text: str, cfg: Config) -> List[str]:
    """Turn a gate error into what would change the answer."""
    prof = cfg.profile
    out = []
    low = text.lower()
    if "no autoantibody result" in low:
        out.append("An anti-HMGCR antibody blood test. It is the single most useful missing "
                   "piece: it decides whether two of the three arms apply at all.")
    if "autoantigen here is" in low:
        out.append("Nothing in this tool fits a different antibody. A construct would have "
                   "to be designed against that antigen instead - the same approach, a "
                   "different target.")
    if "there is no identified autoantigen" in low:
        out.append("Repeating the antibody test, since a low level can be missed. The "
                   "shield arm does not need it either way.")
    if "still being taken" in low:
        out.append("This is a design precondition, not advice: these designs assume the "
                   "statin has already been stopped. Whether and when to stop one is a "
                   "decision for you and your doctor, and not something this tool should "
                   "weigh in on.")
    if "none of the alleles" in low or "no hla-drb1 type was supplied" in low:
        out.append("Either an HLA-DRB1 tissue type, or simply choosing the whole-domain "
                   "payload instead, which needs no type at all.")
    if "records no sarcolemmal c5b-9" in low:
        out.append("A re-read of the biopsy, or a stain on a different block. This arm "
                   "rests entirely on that one finding.")
    if "neutralising titre" in low:
        out.append("Re-testing against the specific capsid chosen, since these antibodies "
                   "are capsid-specific - another capsid in the catalogue may still work. "
                   "The cell-based arm is unaffected by this entirely.")
    if "does not contain the epitope" in low:
        out.append("A construct built against the region your own antibody binds. The "
                   "approach is unchanged; the piece of the protein used is not.")
    if "live hmgcr active site" in low:
        out.append("The equivalent payload with the active site disabled, which carries the "
                   "same recognisable parts without the enzyme activity.")
    if prof.ck is None and not out:
        out.append("An enzyme (creatine kinase) level, to show how active things are now.")
    return out


def recommend(cfg: Config, catalytic_start: int = 0) -> List[Recommendation]:
    """Every payload, ranked, with the reason attached.

    Runs the real gate - the same one the command line runs - so a recommendation here can
    never clear something the designer would refuse.
    """
    from .patient.gate import run_gate

    activity = _activity(cfg)
    order = ARM_ORDER[activity]
    out: List[Recommendation] = []

    for key, pay in PAYLOADS.items():
        arm = pay["arm"]
        gate = run_gate(cfg, key, catalytic_start)
        errors = [t for lv, t in gate.findings if lv == "error"]
        is_default = key == PROGRAMS[arm]["default"]

        if gate.cleared:
            status = "recommended" if is_default else "possible"
            rank = order.index(arm)
            score = 100 - rank * 10 - (0 if is_default else 5)
            reason = "%s\n\n%s" % (PLAIN[arm], _why_here(arm, cfg, activity))
            if not is_default:
                reason += ("\n\nThis is the alternative payload for this arm rather than the "
                           "first choice: %s" % _alt_note(key))
            blockers, unblock = [], []
        else:
            status, score = "blocked", 0.0
            reason = PLAIN[arm]
            blockers = errors
            unblock = []
            for text in errors:
                for item in _unblock(text, cfg):
                    if item not in unblock:
                        unblock.append(item)

        out.append(Recommendation(
            arm=arm, payload=key, title="%s - %s" % (PROGRAMS[arm]["name"].split(" (")[0], key),
            reason=reason, status=status, limits=LIMITS[arm], blockers=blockers,
            unblock=unblock, gate=gate, score=score))

    out.sort(key=lambda r: (-r.score, r.arm, r.payload))
    return out


def _alt_note(key: str) -> str:
    notes = {
        "HMGCR-CD-Fc": "it circulates in the blood rather than staying in the liver, which "
                       "lengthens its reach but means existing antibody can bind it.",
        "HMGCR-epitope-string": "it uses selected fragments rather than the whole region, "
                                "which is smaller but only works for certain tissue types.",
        "HMGCR-CD-active": "it is listed for comparison and the designer refuses to build "
                           "it.",
        "HMGCR-CAAR-28z": "it uses a different internal signal that acts faster but does "
                          "not last as long, which matters for clearing out a cell "
                          "population.",
        "CD59": "it blocks the very last step of the damage only.",
        "CD55": "it blocks an earlier step, which also quietens the signals that call in "
                "scavenging immune cells.",
        "CD55-CD59": "it blocks both steps at once.",
    }
    return notes.get(key, "see the payload note in the design output.")


def suggest_regimen(recs: List[Recommendation], cfg: Config) -> Optional[Tuple[str, str]]:
    """Whether two vectors together beat any one of them, and why.  (name, reason)."""
    cleared = {r.arm for r in recs if r.status in ("recommended", "possible")}
    if "tolerance" not in cleared:
        return None
    activity = _activity(cfg)
    if "deletion" in cleared and activity in ("active", "very-active"):
        return ("delete+tolerise", REGIMENS["delete+tolerise"]["tip"] +
                "\n\nFor you specifically: the enzyme level says the disease is active, so "
                "something has to act sooner than tolerance can - and clearing the "
                "antibody-producing cells first is what gives the slower arm a repertoire "
                "worth keeping tolerant.")
    if "shield" in cleared and activity in ("active", "very-active"):
        return ("shield+tolerise", REGIMENS["shield+tolerise"]["tip"] +
                "\n\nFor you specifically: this is the pairing that protects muscle now "
                "without removing any part of your immune system, which is the gentler of "
                "the two combinations.")
    return None


def basis_text(rec: Recommendation, cfg: Config) -> str:
    """What this design was chosen on, recorded in the design output itself."""
    prof = cfg.profile
    bits = ["Chosen by the guided walkthrough from: antibody %s" % prof.antibody]
    if prof.ck is not None:
        bits.append("creatine kinase %g U/L" % prof.ck)
    if prof.titer is not None:
        bits.append("titre %g %s" % (prof.titer, prof.titer_unit or "units"))
    if prof.hla_drb1:
        bits.append("HLA-DRB1 %s" % ", ".join(prof.hla_drb1))
    bits.append("statin %s" % prof.statin)
    bits.append("biopsy C5b-9 %s" % prof.biopsy_c5b9)
    bits.append("epitope mapping %s" % prof.epitope_domain)
    head = ", ".join(bits) + "."
    return ("%s\nArm: %s. Payload: %s.\n%s\n\nThese are design suggestions, not predictions "
            "of response and not treatment recommendations. %s"
            % (head, rec.arm, rec.payload, rec.reason.replace("\n\n", " "),
               ANTIBODIES.get(prof.antibody, {}).get("note", "")))
