"""The point-and-click window: everything about it that can be checked without a display.

samvd_easy.py imports tkinter at module scope, and this machine has no tkinter, so the
window itself cannot be rendered or driven here. That is exactly why samvd/easy.py exists:
the questions, the answer handling and the save step were moved out of the window so the
suite reaches them. What remains in samvd_easy.py is widgets, and the checks at the bottom
of this file are static - parsing the source rather than importing it - because a name it
imports that does not exist would otherwise fail only on a user's machine, at the moment
they double-click it.
"""

import ast
import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from samvd.advise import recommend                                            # noqa: E402
from samvd.easy import (EASY_DETARGET, NOT_IN_EASY, QUESTIONS, build_and_save,  # noqa: E402
                        build_profile, default_answers, describe_ck, parse_ck,
                        parse_hla)
from samvd.model import Config, Profile                                       # noqa: E402
from samvd.parts.immunology import ANTIBODIES, CK_ACTIVE, COMPLEMENT_EVIDENCE  # noqa: E402
from samvd.parts.programs import PROGRAMS                                     # noqa: E402
from samvd.patient.profile import STATIN_VALUES                               # noqa: E402

EASY_PY = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       "samvd_easy.py")


class Questions(unittest.TestCase):
    def test_every_question_names_a_real_profile_field(self):
        blank = Profile()
        for q in QUESTIONS:
            self.assertTrue(hasattr(blank, q["key"]), q["key"])

    def test_every_option_value_is_one_the_profile_reader_accepts(self):
        """The window must not be able to collect an answer the gate then rejects: a window
        cannot explain a parser error."""
        vocabulary = {"antibody": set(ANTIBODIES), "statin": set(STATIN_VALUES),
                      "biopsy_c5b9": set(COMPLEMENT_EVIDENCE)}
        for q in QUESTIONS:
            allowed = vocabulary[q["key"]]
            for value, _label, _blurb in q["options"]:
                self.assertIn(value, allowed, "%s: %s" % (q["key"], value))

    def test_every_option_explains_itself(self):
        for q in QUESTIONS:
            self.assertTrue(q["help"].strip(), q["key"])
            for value, label, blurb in q["options"]:
                self.assertTrue(label.strip(), value)
                self.assertGreater(len(blurb), 40, "%s: %r" % (value, blurb))

    def test_the_last_option_is_always_the_unsure_one(self):
        """default_answers() takes the last option of each question, so that ordering is
        load-bearing: it is what makes a click-through land on "not known"."""
        for q in QUESTIONS:
            last = q["options"][-1]
            self.assertTrue(any(w in last[1].lower() for w in
                                ("don't know", "not sure", "doesn't say")),
                            "%s last option is %r" % (q["key"], last[1]))

    def test_the_wording_avoids_the_jargon(self):
        for q in QUESTIONS:
            text = " ".join([q["title"], q["help"]] +
                            [l + " " + b for _v, l, b in q["options"]]).lower()
            for word in ("payload", "cassette", "capsid", "tolerogen", "haplotype",
                         "serology", "titre", "epitope"):
                self.assertNotIn(word, text, "%s mentions %r" % (q["key"], word))

    def test_the_statin_question_defers_to_the_patients_doctor(self):
        q = next(q for q in QUESTIONS if q["key"] == "statin")
        text = (q["help"] + " ".join(b for _v, _l, b in q["options"])).lower()
        self.assertIn("never tell you to stop", text)
        self.assertIn("your doctor", text)

    def test_the_documented_gap_is_not_empty(self):
        self.assertTrue(NOT_IN_EASY)
        self.assertTrue(all(":" in item for item in NOT_IN_EASY))


class Answers(unittest.TestCase):
    def test_a_full_answer_set_becomes_a_usable_profile(self):
        p = build_profile({"antibody": "anti-HMGCR", "statin": "stopped",
                           "biopsy_c5b9": "present"}, ck=6400.0, hla=["DRB1*11:01"])
        self.assertEqual((p.antibody, p.statin, p.biopsy_c5b9), ("anti-HMGCR", "stopped",
                                                                 "present"))
        self.assertEqual(p.ck, 6400.0)
        self.assertEqual(p.hla_drb1, ["DRB1*11:01"])
        self.assertEqual(p.epitope_domain, "unmapped")

    def test_an_unknown_question_key_is_rejected(self):
        """A typo would otherwise leave that field at its default, and every default here
        means "not known" - so a window that stopped collecting one of its own answers
        would look exactly like one that collected it."""
        with self.assertRaises(ValueError):
            build_profile({"antibidy": "anti-HMGCR"})

    def test_an_answer_that_was_never_offered_is_rejected(self):
        with self.assertRaises(ValueError):
            build_profile({"antibody": "anti-Jo1"})

    def test_a_missing_answer_falls_back_to_not_known(self):
        p = build_profile({})
        self.assertEqual(p.antibody, "unknown")
        self.assertEqual(p.statin, "unknown")
        self.assertEqual(p.biopsy_c5b9, "not-done")

    def test_clicking_through_without_reading_holds_back_the_targeted_arms(self):
        """The failure that costs nothing, instead of the one that misleads."""
        cfg = Config(profile=build_profile(default_answers()))
        for r in recommend(cfg):
            if r.arm in ("tolerance", "deletion"):
                self.assertEqual(r.status, "blocked", r.payload)

    def test_ck_accepts_what_people_type(self):
        self.assertEqual(parse_ck("6400"), 6400.0)
        self.assertEqual(parse_ck(" 6,400 "), 6400.0)
        self.assertEqual(parse_ck("6400 U/L"), 6400.0)
        self.assertIsNone(parse_ck(""))
        self.assertIsNone(parse_ck("   "))

    def test_a_bad_ck_is_explained_without_jargon(self):
        with self.assertRaises(ValueError) as cm:
            parse_ck("quite high")
        message = str(cm.exception).lower()
        self.assertIn("just the number", message)
        for word in ("parse", "float", "invalid literal", "valueerror", "field"):
            self.assertNotIn(word, message)

    def test_hla_accepts_the_spellings_people_have(self):
        self.assertEqual(parse_hla("11:01, 03:01"), ["DRB1*11:01", "DRB1*03:01"])
        self.assertEqual(parse_hla("HLA-DRB1*11:01"), ["DRB1*11:01"])
        self.assertEqual(parse_hla(""), [])

    def test_a_single_field_hla_is_refused(self):
        with self.assertRaises(ValueError):
            parse_hla("11")

    def test_the_ck_echo_names_the_threshold_behaviour(self):
        self.assertIn("active", describe_ck(CK_ACTIVE))
        self.assertIn("quiet", describe_ck(CK_ACTIVE - 1))
        self.assertIn("missing piece", describe_ck(None))


class Saving(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.cfg = Config(profile=build_profile(
            {"antibody": "anti-HMGCR", "statin": "stopped", "biopsy_c5b9": "present"},
            ck=6400.0))
        self.top = [r for r in recommend(self.cfg) if r.status != "blocked"][0]

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def test_it_writes_all_five_files(self):
        paths = build_and_save(self.top, self.cfg, self.dir)
        self.assertEqual(sorted(os.path.basename(p).split(".", 1)[1] for p in paths),
                         ["fasta", "gate.txt", "gb", "svg", "txt"])

    def test_it_records_what_the_advice_rested_on(self):
        build_and_save(self.top, self.cfg, self.dir)
        summary = [p for p in os.listdir(self.dir) if p.endswith(".txt")
                   and not p.endswith(".gate.txt")][0]
        with open(os.path.join(self.dir, summary), encoding="utf-8") as fh:
            text = fh.read()
        self.assertIn("Design basis", text)
        self.assertIn("anti-HMGCR", text)
        self.assertIn("not predictions of response", text)

    def test_each_arm_gets_its_own_detargeting(self):
        self.assertEqual(set(EASY_DETARGET), set(PROGRAMS))
        for arm, expected in EASY_DETARGET.items():
            cfg = Config(profile=build_profile(
                {"antibody": "anti-HMGCR", "statin": "stopped", "biopsy_c5b9": "present"},
                ck=6400.0))
            rec = next(r for r in recommend(cfg)
                       if r.arm == arm and r.status != "blocked")
            build_and_save(rec, cfg, self.dir)
            self.assertEqual(cfg.detarget, expected, arm)

    def test_a_stale_catalogue_choice_cannot_leak_between_builds(self):
        """The window asks no catalogue questions, so a Config reused across two saves must
        take the second arm's defaults rather than the first arm's capsid."""
        cfg = self.cfg
        shield = next(r for r in recommend(cfg) if r.arm == "shield"
                      and r.status != "blocked")
        build_and_save(shield, cfg, self.dir)
        deletion = next(r for r in recommend(cfg) if r.arm == "deletion"
                        and r.status != "blocked")
        paths = build_and_save(deletion, cfg, os.path.join(self.dir, "second"))
        self.assertTrue(any("pLV" in os.path.basename(p) for p in paths), paths)


class WindowSource(unittest.TestCase):
    """Static checks on samvd_easy.py, which cannot be imported without tkinter."""

    def setUp(self):
        with open(EASY_PY, encoding="utf-8") as fh:
            self.source = fh.read()
        self.tree = ast.parse(self.source)

    def test_it_parses(self):
        self.assertTrue(self.tree.body)

    def test_every_name_it_imports_from_the_package_exists(self):
        """A missing name would fail only on a user's machine, when they double-click."""
        import importlib
        checked = 0
        for node in ast.walk(self.tree):
            if not isinstance(node, ast.ImportFrom) or not (node.module or "").startswith("samvd"):
                continue
            module = importlib.import_module(node.module)
            for alias in node.names:
                self.assertTrue(hasattr(module, alias.name),
                                "%s has no %s" % (node.module, alias.name))
                checked += 1
        self.assertGreater(checked, 10)

    def test_the_path_is_fixed_before_the_package_is_imported(self):
        """Double-clicking can start a script with the working directory anywhere, so the
        package next to the file has to be found explicitly."""
        fix = self.source.index("sys.path.insert(0, HERE)")
        first_import = self.source.index("from samvd.")
        self.assertLess(fix, first_import)

    def test_tkinter_is_imported_defensively(self):
        """A missing tkinter must produce the instructions, not a traceback."""
        guard = self.source.index("import tkinter")
        self.assertIn("try:", self.source[max(0, guard - 60):guard])
        self.assertIn("python3-tk", self.source)
        self.assertIn("python3 -m samvd --friendly", self.source)

    def test_it_keeps_no_question_data_of_its_own(self):
        """The questions live in samvd/easy.py so they are covered by tests; a second copy
        here would drift from the one that is checked."""
        assigned = {t.id for node in ast.walk(self.tree)
                    if isinstance(node, ast.Assign) for t in node.targets
                    if isinstance(t, ast.Name)}
        self.assertNotIn("QUESTIONS", assigned)

    def test_it_does_not_rebuild_a_profile_by_hand(self):
        """build_profile validates; a hand-built Profile in the window would not."""
        self.assertNotIn("Profile(", self.source)

    def test_failures_are_shown_rather_than_vanishing(self):
        """A double-clicked script that fails usually closes before anything can be read."""
        self.assertIn("traceback.format_exc()", self.source)
        self.assertIn("messagebox.showerror", self.source)

    def test_it_is_runnable_as_a_script(self):
        self.assertIn('if __name__ == "__main__":', self.source)
        self.assertTrue(any(isinstance(n, ast.FunctionDef) and n.name == "main"
                            for n in self.tree.body))

    def _function(self, name):
        return next(n for n in ast.walk(self.tree)
                    if isinstance(n, ast.FunctionDef) and n.name == name)

    def test_an_unreadable_file_never_traps_the_user_on_the_page(self):
        """Every outcome of reading a sequence file is survivable - an unreadable or
        unrecognised file just leaves the design on the reference sequence - so every exit
        must let the page be left. A falsy one would strand someone behind a file they
        cannot fix."""
        exits = [n for n in ast.walk(self._function("_load_sequence"))
                 if isinstance(n, ast.Return)]
        self.assertGreaterEqual(len(exits), 4)
        for node in exits:
            self.assertIs(getattr(node.value, "value", None), True,
                          "a falsy exit from _load_sequence blocks the page")

    def test_every_box_the_window_offers_is_actually_read(self):
        """A text box whose value is never collected is worse than no box: the answer is
        on screen, so it looks taken. This caught the pasted-path case, where only the
        Browse button was read."""
        created = {t.attr for node in ast.walk(self.tree)
                   if isinstance(node, ast.Assign) for t in node.targets
                   if isinstance(t, ast.Attribute) and t.attr.endswith("_var")}
        self.assertTrue(created)
        collected = ast.dump(self._function("_save_page"))
        for name in sorted(created):
            self.assertIn(name, collected, "%s is never read when leaving a page" % name)

    def test_it_says_what_it_is_not(self):
        text = self.source.lower()
        self.assertIn("not medical advice", text)
        self.assertIn("tested in this disease in anyone", text)
        self.assertIn("neurologist", text)

    def test_no_line_tells_anyone_to_change_a_medication(self):
        text = self.source.lower()
        for phrase in ("you should stop", "stop taking", "stop your statin",
                       "start taking", "discontinue your"):
            self.assertNotIn(phrase, text, phrase)


if __name__ == "__main__":
    unittest.main()
