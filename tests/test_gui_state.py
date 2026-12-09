"""The window is the default entry point and the one hardest to test, so what can be
checked without a display is checked here.

app.py imports tkinter at module scope, so on a machine without it the module is
unimportable and nothing inside it can be exercised.  The two things that can still go
wrong silently are checked statically: the set of fields the window collects, and whether
the window offers a choice the designer would then reject.
"""

import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from samvd.gui.state import GUI_DEFAULTS, build_config                   # noqa: E402
from samvd.parts.elements import CAPSIDS, capsids_for_backbone           # noqa: E402
from samvd.parts.payloads import PAYLOADS                                # noqa: E402
from samvd.parts.programs import PROGRAMS                                # noqa: E402

APP = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "samvd", "gui", "app.py")


class StateWithoutTk(unittest.TestCase):
    def test_the_mapping_imports_without_tkinter(self):
        """state.py must not import app.py, or the mapping becomes untestable on exactly
        the machines where the window cannot run."""
        with open(os.path.join(os.path.dirname(APP), "state.py"), encoding="utf-8") as fh:
            source = fh.read()
        # The prose may name tkinter; an import of it is what would break the test machine.
        self.assertIsNone(re.search(r"^\s*(import tkinter|from tkinter)", source, re.M))
        self.assertIsNone(re.search(r"^\s*from \.app", source, re.M))

    def test_defaults_build_a_usable_config(self):
        cfg = build_config({})
        self.assertEqual(cfg.program, "tolerance")
        self.assertEqual(cfg.payload, PROGRAMS["tolerance"]["default"])
        self.assertEqual(cfg.capsid, PROGRAMS["tolerance"]["capsid"])

    def test_every_default_is_a_real_catalogue_entry(self):
        self.assertIn(GUI_DEFAULTS["program"], PROGRAMS)
        self.assertIn(GUI_DEFAULTS["payload"], PAYLOADS)
        self.assertIn(GUI_DEFAULTS["capsid"], CAPSIDS)

    def test_blank_detargeting_means_the_arms_default(self):
        self.assertEqual(build_config({"program": "shield", "payload": "CD59",
                                       "capsid": "AAVrh74"}).detarget, ["miR-122x2"])
        self.assertEqual(build_config({"detarget": "none"}).detarget, [])


class WindowSource(unittest.TestCase):
    """Static checks on app.py, which cannot be imported on a machine without tkinter."""

    def setUp(self):
        with open(APP, encoding="utf-8") as fh:
            self.source = fh.read()

    def test_the_collected_fields_are_exactly_the_mapped_fields(self):
        body = self.source.split("def _values", 1)[1].split("def _config", 1)[0]
        collected = set(re.findall(r'"(\w+)":\s*self\.', body))
        self.assertEqual(collected, set(GUI_DEFAULTS),
                         "the window and state.py disagree about which fields exist")

    def test_the_capsid_list_follows_the_arm(self):
        """The arms do not share a backbone, so a window offering the whole capsid
        catalogue would present choices resolve_parts rejects."""
        self.assertIn("capsids_for_backbone(P[\"vector\"])", self.source)

    def test_the_window_has_a_gate_only_button(self):
        self.assertIn("Run gate only", self.source)

    def test_the_window_shows_the_allele_rule(self):
        self.assertIn("identity", self.source)
        self.assertIn("function", self.source)


class CapsidLists(unittest.TestCase):
    def test_each_arms_capsids_match_its_backbone(self):
        for name, P in PROGRAMS.items():
            offered = capsids_for_backbone(P["vector"])
            self.assertTrue(offered, name)
            self.assertIn(P["capsid"], offered, name)
            for capsid in offered:
                self.assertEqual(CAPSIDS[capsid]["backbone"], P["vector"], capsid)


if __name__ == "__main__":
    unittest.main()
