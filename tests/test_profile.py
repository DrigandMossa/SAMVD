"""Profile intake.  Every reader here fails closed, and these tests say why that matters:
each default means "not known", and the gate stops at "not known", so a value that quietly
fell back to a default would turn a stop into a pass while looking like a profile that was
read.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from samvd.patient.profile import (normalise_allele, parse_profile,            # noqa: E402
                                   profile_lines, read_profile)


class Parsing(unittest.TestCase):
    def test_a_full_profile_round_trips(self):
        p = parse_profile("""
        # a comment
        antibody: anti-HMGCR
        titer: 180 CU
        ck: 6400
        hla-drb1: 11:01,03:01
        statin: stopped
        biopsy-c5b9: present
        aav-nab: 2
        epitope-domain: catalytic
        note: statin withdrawn ten weeks ago
        """)
        self.assertEqual(p.antibody, "anti-HMGCR")
        self.assertEqual((p.titer, p.titer_unit), (180.0, "CU"))
        self.assertEqual(p.ck, 6400.0)
        self.assertEqual(p.hla_drb1, ["DRB1*11:01", "DRB1*03:01"])
        self.assertEqual(p.statin, "stopped")
        self.assertEqual(p.biopsy_c5b9, "present")
        self.assertEqual(p.aav_nab, 2.0)
        self.assertEqual(p.epitope_domain, "catalytic")
        self.assertEqual(len(p.notes), 1)

    def test_an_empty_profile_knows_nothing(self):
        p = parse_profile("")
        self.assertEqual(p.antibody, "unknown")
        self.assertEqual(p.statin, "unknown")
        self.assertIsNone(p.ck)
        self.assertEqual(p.hla_drb1, [])

    def test_tab_separated_lines_work_too(self):
        p = parse_profile("antibody\tanti-HMGCR\nck\t900\n")
        self.assertEqual((p.antibody, p.ck), ("anti-HMGCR", 900.0))

    def test_case_is_not_load_bearing(self):
        self.assertEqual(parse_profile("ANTIBODY: Anti-HMGCR").antibody, "anti-HMGCR")


class FailsClosed(unittest.TestCase):
    def test_an_unknown_field_is_an_error(self):
        with self.assertRaises(ValueError) as cm:
            parse_profile("antibidy: anti-HMGCR")
        self.assertIn("unknown field", str(cm.exception))

    def test_an_unrecognised_antibody_is_an_error_not_a_default(self):
        with self.assertRaises(ValueError):
            parse_profile("antibody: anti-Jo1")

    def test_an_unrecognised_statin_value_is_an_error(self):
        with self.assertRaises(ValueError):
            parse_profile("statin: yes")

    def test_an_unrecognised_biopsy_value_is_an_error(self):
        with self.assertRaises(ValueError):
            parse_profile("biopsy-c5b9: maybe")

    def test_a_non_numeric_ck_is_an_error(self):
        with self.assertRaises(ValueError):
            parse_profile("ck: high")

    def test_a_repeated_field_is_an_error(self):
        with self.assertRaises(ValueError):
            parse_profile("ck: 100\nck: 200")

    def test_notes_may_repeat(self):
        self.assertEqual(len(parse_profile("note: one\nnote: two").notes), 2)

    def test_a_missing_profile_file_is_an_error(self):
        with self.assertRaises(ValueError):
            read_profile("/no/such/profile.txt")


class Alleles(unittest.TestCase):
    def test_every_spelling_lands_on_one_form(self):
        for raw in ("11:01", "DRB1*11:01", "HLA-DRB1*11:01", "drb1_11_01", "*11:01"):
            self.assertEqual(normalise_allele(raw), "DRB1*11:01", raw)

    def test_an_allele_group_alone_is_refused(self):
        """DRB1*11 is not DRB1*11:01. Accepting it would claim a restriction match the
        typing never established, which is the one thing this field is read for."""
        with self.assertRaises(ValueError) as cm:
            normalise_allele("DRB1*11")
        self.assertIn("not specific enough", str(cm.exception))

    def test_a_blank_allele_is_dropped_not_invented(self):
        self.assertEqual(normalise_allele("  "), "")


class Reporting(unittest.TestCase):
    def test_unsupplied_fields_read_as_not_given(self):
        lines = profile_lines(parse_profile(""))
        self.assertTrue(any("not given" in line for line in lines))
        self.assertTrue(any("not typed" in line for line in lines))

    def test_the_report_shows_every_field(self):
        self.assertEqual(len(profile_lines(parse_profile("ck: 1"))), 8)


if __name__ == "__main__":
    unittest.main()
