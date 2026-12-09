"""The example set has to do what its own README says it does.

An example whose planted variants no longer land where the README claims is worse than no
example: it is a worked demonstration of the wrong behaviour, and it is the first thing
anyone runs.
"""

import os
import re
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from samvd.cli.example import INSIDE_POS, OUTSIDE_POS, write_example      # noqa: E402
from samvd.design.builder import build_design                             # noqa: E402
from samvd.model import Config                                            # noqa: E402
from samvd.parts.payloads import TARGET                                   # noqa: E402
from samvd.patient.profile import read_profile                            # noqa: E402
from samvd.seqops import read_fasta                                       # noqa: E402


class Example(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        write_example(self.dir)

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def path(self, name):
        return os.path.join(self.dir, name)

    def seq(self, name):
        with open(self.path(name), encoding="utf-8") as fh:
            return read_fasta(fh.read())[0][1]

    def config(self, patient, profile="profile_hmgcr.txt", **kw):
        base = dict(program="tolerance",
                    profile=read_profile(self.path(profile)),
                    patient_seq=self.seq(patient),
                    reference_seq=self.seq("hmgcr_reference.fasta"),
                    detarget=["miR-142x4"])
        base.update(kw)
        return Config(**base)

    def test_it_is_deterministic(self):
        """Without a sorted codon pool a fixed seed still gave a different reference on
        every run, so the variant labels the README names changed each time."""
        other = tempfile.mkdtemp()
        try:
            write_example(other)
            for name in os.listdir(self.dir):
                with open(self.path(name), encoding="utf-8") as a, \
                        open(os.path.join(other, name), encoding="utf-8") as b:
                    self.assertEqual(a.read(), b.read(), name)
        finally:
            shutil.rmtree(other, ignore_errors=True)

    def test_the_reference_is_the_right_length(self):
        self.assertEqual(len(self.seq("hmgcr_reference.fasta")), TARGET["cds"])

    def test_the_planted_positions_fall_where_the_readme_says(self):
        lo, hi = TARGET["catalytic"]
        self.assertTrue(lo <= INSIDE_POS <= hi)
        self.assertFalse(lo <= OUTSIDE_POS <= hi)

    def test_the_inside_variant_is_carried_by_the_construct(self):
        d = build_design(self.config("hmgcr_patient_window.fasta"))
        self.assertEqual(d.gate.allele, "patient")
        self.assertEqual([v.pos for v in d.gate.epitope], [INSIDE_POS])

    def test_the_outside_variant_needs_no_bespoke_campaign(self):
        d = build_design(self.config("hmgcr_patient_outside.fasta"))
        self.assertEqual(d.gate.allele, "patient")
        self.assertEqual(d.gate.epitope, [])

    def test_the_srp_profile_blocks_every_antigen_payload(self):
        for payload in ("HMGCR-CD-dead", "HMGCR-CAAR"):
            d = build_design(self.config("hmgcr_patient_window.fasta", "profile_srp.txt",
                                         program="deletion" if "CAAR" in payload else "tolerance",
                                         payload=payload, capsid="", promoter=None))
            self.assertFalse(d.gate.cleared, payload)

    def test_the_seronegative_profile_leaves_the_shield_available(self):
        blocked = build_design(self.config("hmgcr_patient_window.fasta",
                                           "profile_seronegative.txt"))
        self.assertFalse(blocked.gate.cleared)
        shield = build_design(Config(program="shield", payload="CD59",
                                     profile=read_profile(self.path("profile_seronegative.txt")),
                                     patient_seq=self.seq("cd59_patient.fasta"),
                                     reference_seq=self.seq("cd59_reference.fasta"),
                                     detarget=["miR-122x2"]))
        self.assertTrue(shield.gate.cleared)

    def test_the_cd59_variant_clears_the_functional_rule(self):
        from samvd.patient.parse import read_classifications
        shield = build_design(Config(
            program="shield", payload="CD59",
            profile=read_profile(self.path("profile_hmgcr.txt")),
            patient_seq=self.seq("cd59_patient.fasta"),
            reference_seq=self.seq("cd59_reference.fasta"),
            classifications=read_classifications(self.path("classifications.tsv")),
            detarget=["miR-122x2"]))
        self.assertEqual(shield.gate.allele, "patient")

    def test_the_bin_file_matches_the_planted_haplotype(self):
        from samvd.patient.parse import read_bins
        d = build_design(self.config("hmgcr_patient_window.fasta",
                                     bins=read_bins(self.path("bins.tsv"))))
        self.assertEqual(d.gate.bin_id, "BIN-01")

    def test_every_variant_label_in_the_side_files_is_real(self):
        """A label in classifications.tsv that no comparison produces is a silent no-op:
        the file would look applied and change nothing."""
        d = build_design(self.config("hmgcr_patient_window.fasta"))
        called = {v.label for v in d.gate.variants}
        with open(self.path("classifications.tsv"), encoding="utf-8") as fh:
            labels = [line.split()[0] for line in fh if line.strip()
                      and not line.startswith("#")]
        hmgcr = [lab for lab in labels if re.match(r"^[A-Z](%d|%d)[A-Z]$"
                                                   % (INSIDE_POS, OUTSIDE_POS), lab)]
        self.assertTrue(hmgcr)
        self.assertTrue(any(lab in called for lab in hmgcr))

    def test_the_readme_lists_only_runnable_files(self):
        with open(self.path("README.txt"), encoding="utf-8") as fh:
            text = fh.read()
        for name in re.findall(r"[\w.-]+\.(?:fasta|tsv|txt)", text):
            self.assertTrue(os.path.exists(self.path(name)), name)


if __name__ == "__main__":
    unittest.main()
