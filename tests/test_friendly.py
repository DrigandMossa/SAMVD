"""The guided walkthrough and the ranking behind it.

A friendly wrapper is the easiest place to lose the things the gate exists to enforce, so
these tests pin the places where that could happen quietly: a recommendation clearing
something the designer would refuse, a blocked design shown without its reason, jargon
reaching a patient-facing line, and advice about medication appearing where none belongs.
"""

import io
import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from samvd.advise import (PLAIN, PLAIN_WARNINGS, basis_text, identify_gene,      # noqa: E402
                          plain_warning, recommend, suggest_regimen,
                          what_the_sequence_decides)
from samvd.friendly import Console, run                                          # noqa: E402
from samvd.model import Config                                                   # noqa: E402
from samvd.parts.payloads import PAYLOADS, TARGET                                # noqa: E402
from samvd.parts.programs import PROGRAMS                                        # noqa: E402
from tests.test_gate import good_profile, make_cds, mutate                       # noqa: E402

REF = make_cds(TARGET["aa"])
PAT = mutate(REF, 700)


def cfg(**kw):
    base = dict(profile=good_profile())
    base.update(kw)
    return Config(**base)


class Ranking(unittest.TestCase):
    def test_every_payload_is_accounted_for(self):
        self.assertEqual({r.payload for r in recommend(cfg())}, set(PAYLOADS))

    def test_nothing_clears_here_that_the_designer_would_refuse(self):
        """The ranking runs the real gate, so a recommendation can never disagree with it."""
        for r in recommend(cfg(profile=good_profile(antibody="anti-SRP"))):
            if r.arm != "shield":
                self.assertEqual(r.status, "blocked", r.payload)
        for r in recommend(cfg()):
            self.assertEqual(r.status == "blocked", not r.gate.cleared, r.payload)

    def test_the_refused_payload_is_never_recommended(self):
        for r in recommend(cfg()):
            if r.payload == "HMGCR-CD-active":
                self.assertEqual(r.status, "blocked")

    def test_active_disease_puts_a_fast_arm_first(self):
        top = recommend(cfg(profile=good_profile(ck=9000.0)))[0]
        self.assertIn(top.arm, ("shield", "deletion"))

    def test_quiet_disease_puts_tolerance_first(self):
        top = recommend(cfg(profile=good_profile(ck=200.0)))[0]
        self.assertEqual(top.arm, "tolerance")

    def test_the_reason_cites_the_patients_own_number(self):
        top = recommend(cfg(profile=good_profile(ck=6400.0)))[0]
        self.assertIn("6400", top.reason)

    def test_the_lead_payload_outranks_its_alternatives(self):
        recs = {r.payload: r for r in recommend(cfg(profile=good_profile(ck=200.0)))}
        self.assertGreater(recs["HMGCR-CD-dead"].score, recs["HMGCR-CD-Fc"].score)
        self.assertEqual(recs["HMGCR-CD-dead"].status, "recommended")
        self.assertEqual(recs["HMGCR-CD-Fc"].status, "possible")

    def test_every_recommendation_states_what_it_will_not_do(self):
        for r in recommend(cfg()):
            self.assertTrue(r.limits.strip(), r.payload)

    def test_every_blocked_design_carries_a_reason(self):
        for r in recommend(cfg(profile=good_profile(antibody="unknown"))):
            if r.status == "blocked":
                self.assertTrue(r.blockers, r.payload)

    def test_a_blocked_design_says_what_would_change_it(self):
        """For someone reading their own result, the exit is the only actionable half."""
        blocked = [r for r in recommend(cfg(profile=good_profile(antibody="unknown")))
                   if r.status == "blocked"]
        self.assertTrue(blocked)
        for r in blocked:
            self.assertTrue(r.unblock, r.payload)
            self.assertTrue(any("antibody" in u.lower() for u in r.unblock), r.payload)

    def test_seronegative_still_gets_one_arm(self):
        recs = recommend(cfg(profile=good_profile(antibody="seronegative")))
        fits = [r for r in recs if r.status != "blocked"]
        self.assertTrue(fits)
        self.assertEqual({r.arm for r in fits}, {"shield"})


class Regimens(unittest.TestCase):
    def test_active_disease_with_everything_cleared_suggests_pairing(self):
        recs = recommend(cfg(profile=good_profile(ck=9000.0)))
        pair = suggest_regimen(recs, cfg(profile=good_profile(ck=9000.0)))
        self.assertIsNotNone(pair)
        self.assertEqual(pair[0], "delete+tolerise")
        self.assertIn("For you specifically", pair[1])

    def test_no_pairing_suggested_when_tolerance_is_blocked(self):
        prof = good_profile(antibody="seronegative")
        self.assertIsNone(suggest_regimen(recommend(cfg(profile=prof)), cfg(profile=prof)))

    def test_quiet_disease_needs_no_pairing(self):
        prof = good_profile(ck=200.0)
        self.assertIsNone(suggest_regimen(recommend(cfg(profile=prof)), cfg(profile=prof)))


class SequenceHonesty(unittest.TestCase):
    """A sequence file cannot choose an arm, and the walkthrough has to say so."""

    def test_it_says_what_the_sequence_does_not_decide(self):
        text = what_the_sequence_decides(TARGET["gene"], True)
        self.assertIn("does not decide", text)
        self.assertIn("antibody result", text)

    def test_a_missing_sequence_is_explained_not_hidden(self):
        self.assertIn("reference", what_the_sequence_decides("", False))

    def test_the_functional_gene_gets_the_opposite_rule_explained(self):
        text = what_the_sequence_decides("CD59", True)
        self.assertIn("other way round", text)
        self.assertIn("harmless", text)

    def test_genes_are_identified_by_length(self):
        self.assertEqual(identify_gene(REF)[0], "HMGCR")
        self.assertEqual(identify_gene(make_cds(PAYLOADS["CD59"]["aa"]))[0], "CD59")
        self.assertEqual(identify_gene(make_cds(PAYLOADS["CD55"]["aa"]))[0], "CD55")

    def test_an_unrecognised_length_is_refused_with_the_numbers(self):
        gene, note = identify_gene(make_cds(77))
        self.assertEqual(gene, "")
        self.assertIn("77", note)
        self.assertIn("HMGCR", note)

    def test_a_header_cannot_override_a_matching_length(self):
        """Length is a property of the sequence; a header is whatever someone typed."""
        gene, _ = identify_gene(REF, ">CD59 mislabelled")
        self.assertEqual(gene, "HMGCR")

    def test_a_header_match_on_a_wrong_length_warns_rather_than_trusting_it(self):
        gene, note = identify_gene(make_cds(500), ">HMGCR partial")
        self.assertEqual(gene, "HMGCR")
        self.assertIn("does not match", note)


class PlainLanguage(unittest.TestCase):
    def test_every_arm_has_a_plain_description(self):
        self.assertEqual(set(PLAIN), set(PROGRAMS))

    def test_the_plain_descriptions_avoid_the_jargon(self):
        for arm, text in PLAIN.items():
            for word in ("payload", "cassette", "capsid", "epitope", "tolerogen",
                         "restriction", "haplotype"):
                self.assertNotIn(word, text.lower(), "%s: %s" % (arm, word))

    def test_known_warnings_are_translated(self):
        for key, _plain in PLAIN_WARNINGS:
            self.assertNotEqual(plain_warning("... %s ..." % key), "... %s ..." % key, key)

    def test_an_untranslated_warning_is_shown_rather_than_dropped(self):
        """Failing unhelpfully technical is safer than failing silent."""
        self.assertEqual(plain_warning("something new and specific"),
                         "something new and specific")

    def test_the_jargon_warnings_a_patient_will_meet_are_covered(self):
        """Every warning the default paths can raise should have a plain form."""
        for prof in (good_profile(), good_profile(ck=None), good_profile(aav_nab=None),
                     good_profile(biopsy_c5b9="not-done"), good_profile(statin="unknown")):
            for r in recommend(cfg(profile=prof)):
                for lv, text in r.gate.findings:
                    if lv != "warn":
                        continue
                    self.assertNotEqual(plain_warning(text), text,
                                        "no plain form: %s" % text[:70])


class NoMedicalAdvice(unittest.TestCase):
    """The walkthrough explains a design precondition about statins. It must never read as
    advice to start or stop one."""

    def test_the_statin_blocker_defers_to_the_patients_doctor(self):
        recs = recommend(cfg(profile=good_profile(statin="ongoing")))
        blocked = [r for r in recs if r.arm == "tolerance" and r.status == "blocked"]
        self.assertTrue(blocked)
        text = " ".join(blocked[0].unblock)
        self.assertIn("decision for you and your doctor", text)
        self.assertIn("not advice", text.lower())

    def test_no_output_tells_anyone_to_stop_a_medication(self):
        out = io.StringIO()
        run(auto=True, out=out, outdir=tempfile.mkdtemp())
        text = out.getvalue().lower()
        for phrase in ("you should stop", "stop taking", "stop your statin",
                       "discontinue your", "start taking"):
            self.assertNotIn(phrase, text, phrase)

    def test_the_walkthrough_says_plainly_what_it_is_not(self):
        out = io.StringIO()
        run(auto=True, out=out, outdir=tempfile.mkdtemp())
        text = out.getvalue().lower()
        self.assertIn("not medical advice", text)
        self.assertIn("has been tested in this disease in anyone", text)
        self.assertIn("neurologist", text)


class Walkthrough(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def test_auto_mode_runs_to_the_end(self):
        out = io.StringIO()
        self.assertEqual(run(auto=True, out=out, outdir=self.dir), 0)
        text = out.getvalue()
        self.assertIn("1 of 3", text)
        self.assertIn("2 of 3", text)
        self.assertIn("3 of 3", text)

    def test_auto_mode_defaults_to_not_known_rather_than_to_fine(self):
        """Every default here means "not known", so the antigen-specific arms must be held
        back in auto mode rather than cleared."""
        out = io.StringIO()
        run(auto=True, out=out, outdir=self.dir)
        text = out.getvalue()
        self.assertIn("NOT FOR YOU", text)
        self.assertIn("antibody blood test", text)

    def test_a_full_session_reaches_a_written_design(self):
        answers = "\n".join(["", "", "1", "6400", "1", "1", "11:01", "1", ""]) + "\n"
        out = io.StringIO()
        code = run(auto=False, out=out, inp=io.StringIO(answers), outdir=self.dir)
        self.assertEqual(code, 0)
        self.assertTrue(os.listdir(self.dir))
        self.assertEqual(sorted(f.split(".", 1)[1] for f in os.listdir(self.dir)),
                         ["fasta", "gate.txt", "gb", "svg", "txt"])

    def test_the_patients_own_sequence_reaches_the_design(self):
        from samvd.cli.example import write_example
        ex = tempfile.mkdtemp()
        try:
            write_example(ex)
            answers = "\n".join([os.path.join(ex, "hmgcr_patient_window.fasta"),
                                 os.path.join(ex, "hmgcr_reference.fasta"),
                                 "1", "200", "1", "1", "11:01", "1", ""]) + "\n"
            out = io.StringIO()
            run(auto=False, out=out, inp=io.StringIO(answers), outdir=self.dir)
            gate = [f for f in os.listdir(self.dir) if f.endswith(".gate.txt")][0]
            with open(os.path.join(self.dir, gate), encoding="utf-8") as fh:
                report = fh.read()
            self.assertIn("Allele delivered: patient", report)
        finally:
            shutil.rmtree(ex, ignore_errors=True)

    def test_declining_the_build_writes_nothing(self):
        answers = "\n".join(["", "", "1", "6400", "1", "1", "", "2", ""]) + "\n"
        out = io.StringIO()
        run(auto=False, out=out, inp=io.StringIO(answers), outdir=self.dir)
        self.assertFalse(os.path.exists(self.dir) and os.listdir(self.dir))

    def test_a_bad_sequence_path_does_not_end_the_session(self):
        """Someone mistyping a path should not lose the questions they have answered."""
        answers = "\n".join(["/no/such/file.fasta", "1", "6400", "1", "1", "", "2", ""]) + "\n"
        out = io.StringIO()
        self.assertEqual(run(auto=False, out=out, inp=io.StringIO(answers),
                             outdir=self.dir), 0)
        self.assertIn("could not be read", out.getvalue())
        self.assertIn("3 of 3", out.getvalue())

    def test_a_protein_fasta_is_rejected_rather_than_cleaned_into_nonsense(self):
        path = os.path.join(self.dir, "protein.fasta")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(">protein\nMKLWQSPFYR" * 5 + "\n")
        answers = "\n".join([path, "1", "6400", "1", "1", "", "2", ""]) + "\n"
        out = io.StringIO()
        run(auto=False, out=out, inp=io.StringIO(answers), outdir=self.dir)
        self.assertIn("reference version", out.getvalue())

    def test_quitting_is_clean(self):
        out = io.StringIO()
        self.assertEqual(run(auto=False, out=out, inp=io.StringIO("q\n"), outdir=self.dir), 0)
        self.assertIn("Leaving", out.getvalue())

    def test_the_basis_is_recorded_in_the_design(self):
        recs = recommend(cfg(profile=good_profile(ck=6400.0)))
        text = basis_text(recs[0], cfg(profile=good_profile(ck=6400.0)))
        self.assertIn("anti-HMGCR", text)
        self.assertIn("6400", text)
        self.assertIn("not predictions of response", text)


class ConsoleBehaviour(unittest.TestCase):
    def test_auto_mode_reads_no_input(self):
        ui = Console(auto=True, out=io.StringIO(), inp=None)
        self.assertEqual(ui.choose("q?", ["a", "b"], default=2), 2)
        self.assertEqual(ui.text("q?", default="x"), "x")

    def test_an_out_of_range_answer_is_re_asked(self):
        out = io.StringIO()
        ui = Console(out=out, inp=io.StringIO("9\n2\n"))
        self.assertEqual(ui.choose("q?", ["a", "b"]), 2)
        self.assertIn("Please type a number", out.getvalue())

    def test_a_non_numeric_number_is_re_asked(self):
        out = io.StringIO()
        ui = Console(out=out, inp=io.StringIO("lots\n500\n"))
        self.assertEqual(ui.number("How much?"), 500.0)

    def test_blank_means_not_known_for_a_number(self):
        self.assertIsNone(Console(out=io.StringIO(), inp=io.StringIO("\n")).number("?"))

    def test_end_of_input_takes_the_default(self):
        ui = Console(out=io.StringIO(), inp=io.StringIO(""))
        self.assertEqual(ui.choose("q?", ["a", "b"], default=1), 1)


if __name__ == "__main__":
    unittest.main()
