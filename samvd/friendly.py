"""A guided walkthrough: answer a few questions, see which designs fit and why.

The plain entry point. `python -m samvd --friendly`, or `python -m samvd.friendly`.

The rest of samvd assumes you know which arm you want and what a payload is.  This asks in
ordinary language instead, reads your sequence file if you have one, runs the same
eligibility gate the command line runs, and then explains every answer - including the
refusals, which are where most of the useful information is.

Written to be honest about three things a friendly wrapper makes easy to blur:

  * A sequence file does not choose a therapy.  It is asked for first because people expect
    to be asked for it, and then the walkthrough says plainly what it does and does not
    settle.
  * "I'm not sure" is a real answer to every question, and the walkthrough says what each
    unknown costs rather than quietly taking a default.  Every default here means "not
    known", and the gate stops at "not known".
  * Nothing here advises stopping a statin, or any other treatment.  A continuing statin
    blocks the antigen-specific designs, so the walkthrough explains the design
    precondition; whether a particular person stops a particular drug is a decision with
    their own clinician.

These are suggestions about which vector to DESIGN.  None of the three approaches has been
tested in this disease in anyone, and designing a vector is the first step of a long
laboratory road, not a treatment.
"""

import os
import sys
import textwrap
from typing import List, Optional, TextIO

from .advise import (basis_text, identify_gene, plain_warning, recommend, suggest_regimen,
                     what_the_sequence_decides)
from .design.builder import build_design
from .export.files import write_outputs
from .model import Config, Profile
from .parts.immunology import CK_ACTIVE
from .parts.payloads import PAYLOADS, TARGET
from .parts.programs import PROGRAMS, REGIMENS
from .patient.parse import read_arg, select_cds
from .patient.profile import normalise_allele
from .seqops import clean_sequence
from .version import __version__

WIDTH = 78


class Quit(Exception):
    """Raised when the user asks to leave."""


class Console:
    """Printing and asking.  In auto mode nothing is read: every question takes its
    default, which makes the whole walkthrough runnable in tests and in CI."""

    def __init__(self, auto: bool = False, out: Optional[TextIO] = None,
                 inp: Optional[TextIO] = None):
        self.auto = auto
        self.out = out or sys.stdout
        self.inp = inp or sys.stdin
        self.answers: List[str] = []

    def say(self, text: str = "", indent: int = 0) -> None:
        pad = " " * indent
        for para in text.split("\n\n"):
            lines = para.split("\n")
            if len(lines) > 1 and all(l.startswith(("  ", "-", "*")) or not l.strip()
                                      for l in lines):
                for l in lines:
                    lead = len(l) - len(l.lstrip())
                    print(textwrap.fill(l.strip(), WIDTH - indent,
                                        initial_indent=pad + " " * lead,
                                        subsequent_indent=pad + " " * (lead + 3)),
                          file=self.out)
            else:
                print(textwrap.fill(" ".join(l.strip() for l in lines), WIDTH - indent,
                                    initial_indent=pad, subsequent_indent=pad), file=self.out)
            print(file=self.out)

    def heading(self, text: str) -> None:
        print("=" * WIDTH, file=self.out)
        print(text, file=self.out)
        print("=" * WIDTH, file=self.out)
        print(file=self.out)

    def rule(self, text: str = "") -> None:
        print("-" * WIDTH, file=self.out)
        if text:
            print(text, file=self.out)
            print("-" * WIDTH, file=self.out)
        print(file=self.out)

    def _read(self, prompt: str) -> Optional[str]:
        print(prompt, end="", file=self.out, flush=True)
        try:
            line = self.inp.readline()
        except (KeyboardInterrupt, EOFError):
            return None
        if line == "":
            return None
        return line.rstrip("\n")

    def choose(self, question: str, options: List[str], default: int = 1,
               notes: Optional[List[str]] = None) -> int:
        """Pick one option by number.  Returns the 1-based number."""
        self.say(question)
        for i, opt in enumerate(options, 1):
            mark = "   (press Enter for this)" if i == default else ""
            print("  %d. %s%s" % (i, opt, mark), file=self.out)
            if notes and notes[i - 1]:
                for l in textwrap.wrap(notes[i - 1], WIDTH - 7):
                    print("       " + l, file=self.out)
        print(file=self.out)
        if self.auto:
            self.answers.append(str(default))
            return default
        while True:
            ans = self._read("Your answer [%d]: " % default)
            if ans is None:
                self.answers.append(str(default))
                return default
            ans = ans.strip()
            if ans.lower() in ("q", "quit", "exit"):
                raise Quit()
            if ans == "":
                self.answers.append(str(default))
                print(file=self.out)
                return default
            if ans.isdigit() and 1 <= int(ans) <= len(options):
                self.answers.append(ans)
                print(file=self.out)
                return int(ans)
            print("Please type a number from 1 to %d, or press Enter for %d."
                  % (len(options), default), file=self.out)

    def text(self, question: str, default: str = "") -> str:
        self.say(question)
        if self.auto:
            self.answers.append(default)
            return default
        ans = self._read("> ")
        print(file=self.out)
        if ans is None:
            self.answers.append(default)
            return default
        if ans.strip().lower() in ("q", "quit", "exit"):
            raise Quit()
        if not ans.strip():
            self.answers.append(default)
            return default
        self.answers.append(ans.strip())
        return ans.strip()

    def number(self, question: str) -> Optional[float]:
        """A number, or None for "I don't know"."""
        while True:
            raw = self.text(question + "\n\nType the number, or press Enter if you do not "
                                       "have it.")
            if not raw.strip():
                return None
            try:
                return float(raw.replace(",", "").split()[0])
            except (ValueError, IndexError):
                if self.auto:
                    return None
                print("That did not look like a number. Try again, or press Enter to skip.",
                      file=self.out)


# ---------------------------------------------------------------------------
# the walkthrough
# ---------------------------------------------------------------------------

def _welcome(ui: Console) -> None:
    ui.heading("samvd %s - which gene therapy designs fit, and why" % __version__)
    ui.say("""This walks through the same decisions the full tool makes, in ordinary
              language, for statin-associated autoimmune myopathy - the muscle disease
              driven by antibodies against a protein called HMGCR.""")
    ui.say("""Three different approaches exist, they do genuinely different things, and
              which ones apply depends on a handful of test results rather than on
              preference. By the end you will have a ranked list with the reasoning
              attached, and the option to generate the actual design files for the top
              one.""")
    ui.rule("Please read this part")
    ui.say("""This is a research design tool. It suggests which vector to DESIGN. None of
              these three approaches has been tested in this disease in anyone, and a
              design is the first step of a long laboratory and regulatory road - not a
              treatment, and not something that can be obtained.""")
    ui.say("""It is not medical advice and it cannot replace your own doctor or
              neurologist. It does not know your history, and it will never suggest
              starting or stopping any medication. What it can do is explain why the
              different approaches exist and what each one would and would not address,
              which is a reasonable thing to bring to a conversation with a specialist.""")
    ui.say("Type q at any question to leave.")


def _ask_sequence(ui: Console) -> tuple:
    """Returns (patient_seq, reference_seq, gene)."""
    ui.rule("1 of 3: your sequence file, if you have one")
    ui.say("""If you have had genetic sequencing, you may have a FASTA file - a text file
              that starts with a line beginning '>' and then the sequence itself. This tool
              can use the coding sequence of HMGCR, or of CD59 or CD55.""")
    ui.say("""You do not need one. Everything below still works without it; the designs are
              simply built from the standard reference version of the gene instead.""")
    path = ui.text("Where is your FASTA file? Paste the full path, or press Enter to skip.")
    if not path.strip():
        ui.say("""No file, so the designs will use the reference version of the gene. That
                  is a normal starting point and for one of the three arms it makes no
                  difference at all.""")
        return "", "", ""

    try:
        text = read_arg(path)
    except (ValueError, OSError) as exc:
        ui.say("That file could not be read: %s" % exc)
        ui.say("""Carrying on without it. The designs will use the reference version of the
                  gene, and you can run this again later with the file.""")
        return "", "", ""

    cleaned, dropped = clean_sequence(select_cds(text, TARGET["gene"])[0])
    if not cleaned:
        ui.say("""No DNA sequence could be read out of that file. It may be a protein
                  sequence, or a compressed or spreadsheet file rather than plain text.
                  Carrying on with the reference version of the gene.""")
        return "", "", ""

    header = text.lstrip().split("\n", 1)[0] if text.lstrip().startswith(">") else ""
    gene, note = identify_gene(cleaned, header)
    ui.say("Read %s bases. %s" % (format(len(cleaned), ","), note))
    if dropped:
        ui.say("(%d characters that were not DNA letters were ignored.)" % dropped)
    if not gene:
        ui.say("""Since the gene could not be identified, it is safer not to use it: the
                  designs will use the reference version. If you know this is the HMGCR
                  coding sequence, the full tool accepts it directly with --patient.""")
        return "", "", ""

    ui.say(what_the_sequence_decides(gene, True))
    ui.say("""One more thing is needed to use your copy: the standard reference copy of the
              same gene, so the two can be compared. Without it there is no way to tell
              which parts of yours differ, and the tool will not guess.""")
    ref_path = ui.text("Where is the reference coding sequence for %s? Press Enter to skip "
                       "and use the reference version throughout." % gene)
    if not ref_path.strip():
        ui.say("""No reference, so your copy cannot be placed against it and the designs
                  will use the reference version. Nothing else changes.""")
        return "", "", gene
    try:
        ref = read_arg(ref_path)
    except (ValueError, OSError) as exc:
        ui.say("That file could not be read: %s. Using the reference version throughout."
               % exc)
        return "", "", gene
    return text, ref, gene


def _ask_profile(ui: Console) -> Profile:
    p = Profile()
    ui.rule("2 of 3: the test results that actually decide this")
    ui.say("""Five questions. Each one explains what it changes, and "I'm not sure" is a
              real answer - it is treated as not known, which is different from treated as
              fine.""")

    choice = ui.choose(
        "Which antibody has been found in your blood?",
        ["Anti-HMGCR", "Anti-SRP", "Neither was found (seronegative)", "I'm not sure"],
        default=4,
        notes=["The antibody that defines statin-associated autoimmune myopathy. All three "
               "approaches are available.",
               "A different antibody, in a related but distinct muscle disease. It points "
               "at a different target protein, so the HMGCR designs do not fit.",
               "Necrotizing myopathy with neither antibody. Two of the three approaches "
               "need a known target, so only the muscle-protection arm applies.",
               "Then the two target-specific approaches will be held back rather than "
               "guessed at. This single blood test is the most useful missing piece."])
    p.antibody = ["anti-HMGCR", "anti-SRP", "seronegative", "unknown"][choice - 1]

    p.ck = ui.number("What is your most recent creatine kinase (CK) level, in U/L?\n\n"
                     "This is the muscle enzyme that leaks into the blood when muscle "
                     "fibres break down. It decides the ORDER of the suggestions: a high "
                     "level means something has to act within weeks, and the most durable "
                     "approach is also the slowest.")
    if p.ck is not None:
        state = "active" if p.ck >= CK_ACTIVE else "relatively quiet"
        ui.say("Noted: %g U/L, which this tool treats as %s." % (p.ck, state))

    choice = ui.choose(
        "Are you still taking a statin?",
        ["No, it has been stopped", "I have never taken one", "Yes, still taking it",
         "I'm not sure"],
        default=4,
        notes=["Then the original trigger has been removed, which is what these designs "
               "assume.",
               "This disease does occur without statin exposure. The designs are the same; "
               "there is simply no exposure to withdraw.",
               "Statins increase the amount of HMGCR in muscle, and HMGCR is the protein "
               "being attacked - so continued exposure keeps raising the target. The "
               "target-specific designs assume it has stopped. This tool will NOT advise "
               "you to stop anything: that is a decision for you and your doctor.",
               "It matters, because it decides whether the target is still being driven "
               "upward."])
    p.statin = ["stopped", "never", "ongoing", "unknown"][choice - 1]

    choice = ui.choose(
        "Did your muscle biopsy report complement (C5b-9) on the muscle fibre surface?",
        ["Yes, it was present", "No, it was looked for and not found",
         "The biopsy did not include that stain, or I'm not sure"],
        default=3,
        notes=["Complement is the part of the immune system that finishes the damage to the "
               "fibre. If it is there, the muscle-protection approach has something "
               "specific to block.",
               "Then the damage here may work another way, and a complement brake would "
               "have nothing to brake.",
               "It is a specific stain and is not always done. Without it the "
               "muscle-protection approach rests on an assumption, and the walkthrough will "
               "say so."])
    p.biopsy_c5b9 = ["present", "absent", "not-done"][choice - 1]

    raw = ui.text("If you have had HLA tissue typing, what are your HLA-DRB1 results?\n\n"
                  "For example: 11:01,03:01. Press Enter if you have not had this done - "
                  "most people have not, and it only matters for one of the payload "
                  "options.\n\n"
                  "This tool reads the type for exactly one purpose: whether a particular "
                  "fragment-based design could be presented to your immune system at all. "
                  "It is NOT used to judge whether you have the disease.")
    if raw.strip():
        try:
            p.hla_drb1 = [normalise_allele(a) for a in raw.replace(";", ",").split(",")
                          if a.strip()]
            ui.say("Noted: %s." % ", ".join(p.hla_drb1))
        except ValueError as exc:
            ui.say("%s Carrying on without the type." % exc)

    ui.say("""Two further results change the designs but are rarely known at this stage, so
              they are left as not known: whether your antibody binds the catalytic part of
              HMGCR (a laboratory mapping test), and whether you already have antibodies
              against the AAV virus used to deliver two of the three designs (a screening
              blood test). Both are flagged in the output rather than assumed.""")
    return p


def _show(ui: Console, cfg: Config, recs: List) -> List:
    ui.rule("3 of 3: what fits, and why")
    good = [r for r in recs if r.status in ("recommended", "possible")]
    blocked = [r for r in recs if r.status == "blocked"]

    if not good:
        ui.say("""None of the designs clears for the answers given. That is a real result
                  rather than a failure, and the reasons below are the useful part: each one
                  names what would change it.""")
    else:
        ui.say("%d design(s) fit, ranked. The top one is the suggestion."
               % len(good))

    seen_arms = set()
    for i, r in enumerate(good, 1):
        first_of_arm = r.arm not in seen_arms
        seen_arms.add(r.arm)
        if not first_of_arm:
            continue
        label = "SUGGESTED" if i == 1 else "ALSO FITS"
        ui.say("%s: %s" % (label, r.title))
        ui.say(r.reason, indent=2)
        ui.say("What it will not do: %s" % r.limits, indent=2)
        # The warnings are where a fitting design says what it is assuming. Leaving them
        # in the technical output only would mean the friendly view presents a design as
        # suitable while the full tool records that it rests on a test nobody has done.
        caveats = [t for lv, t in (r.gate.findings if r.gate else []) if lv == "warn"]
        for c in caveats[:3]:
            ui.say("Worth knowing: %s" % plain_warning(c), indent=2)
        alternatives = [x for x in good if x.arm == r.arm and x.payload != r.payload]
        if alternatives:
            ui.say("Other versions of this same approach: %s."
                   % ", ".join(x.payload for x in alternatives), indent=2)

    if blocked:
        ui.rule("Designs that do not fit, and what would change that")
        shown = set()
        for r in blocked:
            if r.arm in shown:
                continue
            # Every blocked design scores zero, so without this the representative of an
            # arm is whichever payload sorts first alphabetically - naming an alternative
            # payload as the thing that does not fit, when it is the arm that does not.
            lead = next((x for x in blocked if x.arm == r.arm
                         and x.payload == PROGRAMS[x.arm]["default"]), r)
            shown.add(r.arm)
            r = lead
            ui.say("NOT FOR YOU, as things stand: %s" % PROGRAMS[r.arm]["name"].split(" (")[0])
            ui.say(r.reason, indent=2)
            for b in r.blockers[:3]:
                ui.say("Why not: %s" % b, indent=2)
            for u in r.unblock[:3]:
                ui.say("What would change it: %s" % u, indent=2)

    pair = suggest_regimen(recs, cfg)
    if pair:
        name, why = pair
        ui.rule("Two together may beat any one")
        ui.say("%s" % REGIMENS[name]["name"])
        ui.say(why, indent=2)
        ui.say("""The full tool builds both vectors in one run: samvd --regimen %s""" % name,
               indent=2)
    return good


def _offer_build(ui: Console, cfg: Config, good: List, outdir: str) -> List[str]:
    if not good:
        return []
    top = good[0]
    ui.rule("Generate the design files?")
    ui.say("""This writes the actual vector design for the top suggestion: a GenBank file a
              molecular biologist can open, a sequence file, a diagram, a summary of every
              design check, and the full eligibility report showing every decision and the
              reasoning behind it.""")
    choice = ui.choose("Write the design files for %s?" % top.payload,
                       ["Yes", "No, I am just reading"], default=1)
    if choice != 1:
        ui.say("Nothing written. The reasoning above is the useful part anyway.")
        return []

    cfg.program, cfg.payload = top.arm, top.payload
    cfg.capsid, cfg.promoter = "", None
    cfg.detarget = {"tolerance": ["miR-142x4"], "shield": ["miR-122x2"],
                    "deletion": []}[top.arm]
    cfg.basis = basis_text(top, cfg)
    design = build_design(cfg)
    paths = write_outputs(design, outdir)

    ui.say("Written to %s:" % os.path.abspath(outdir))
    for p in paths:
        ui.say("  %s" % os.path.basename(p), indent=2)
    ui.say("""The file ending .gate.txt is the one worth reading: it lists every check, in
              the order it was made, with the reasoning. The file ending .txt lists the
              design warnings - several are expected, because parts of the construct are
              placeholders until verified sequences are supplied.""")
    errors = [t for lv, t in design.messages if lv == "error"]
    if errors:
        ui.say("Note: %d design check(s) reported an error. They are listed in the summary "
               "file." % len(errors))
    return paths


def _closing(ui: Console, good: List) -> None:
    ui.rule("What to do with this")
    if good:
        ui.say("""If you want to take one thing from this: the three approaches are not
                  three versions of the same idea. One retrains the immune system, one
                  removes the cells making the antibody, and one protects the muscle from
                  the damage. They differ in how fast they work, how durable they are, and
                  how much of your immune system they touch - and a specialist in
                  immune-mediated myopathy will recognise all three.""")
    ui.say("""Worth saying again: these are designs, not available treatments, and nothing
              here is medical advice. The treatments that do exist for this disease today
              are different and are well established - that is a conversation for your
              neurologist, who knows your history as this tool does not.""")
    ui.say("For the full tool: samvd --help, or samvd --list for everything in the catalogue.")


def run(auto: bool = False, outdir: str = "samvd_design", out: Optional[TextIO] = None,
        inp: Optional[TextIO] = None) -> int:
    """The whole walkthrough.  Returns an exit status."""
    ui = Console(auto=auto, out=out, inp=inp)
    try:
        _welcome(ui)
        patient, reference, _gene = _ask_sequence(ui)
        profile = _ask_profile(ui)
        cfg = Config(profile=profile, patient_seq=patient, reference_seq=reference)
        recs = recommend(cfg)
        good = _show(ui, cfg, recs)
        _offer_build(ui, cfg, good, outdir)
        _closing(ui, good)
    except Quit:
        print("\nLeaving. Run it again any time.", file=ui.out)
        return 0
    except (ValueError, OSError) as exc:
        print("Error: %s" % exc, file=sys.stderr)
        return 2
    except (KeyboardInterrupt, EOFError):
        print("\nCancelled.", file=sys.stderr)
        return 130
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    import argparse
    p = argparse.ArgumentParser(
        prog="samvd --friendly",
        description="Guided walkthrough: answer a few questions in plain language and see "
                    "which vector designs fit, with the reasoning for each.")
    p.add_argument("--auto", action="store_true",
                   help="run without questions, taking the default answer each time")
    p.add_argument("--out", default="samvd_design", help="folder for the design files")
    a = p.parse_args(argv)
    return run(auto=a.auto, outdir=a.out)


if __name__ == "__main__":
    sys.exit(main())
