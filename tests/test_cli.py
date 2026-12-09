"""Command line, exports, and the agreement between the three entry points.

The parity tests matter more than they look: the window, the prompts and the flags each
build a Config of their own, and that is exactly how one entry point quietly stops
enforcing a rule the other two enforce.
"""

import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from samvd.cli.args import build_parser, config_from_args, default_detarget   # noqa: E402
from samvd.cli.run import main                                               # noqa: E402
from samvd.design.builder import build_design, resolve_parts                  # noqa: E402
from samvd.export.files import write_outputs                                  # noqa: E402
from samvd.export.gatereport import to_gate_report                            # noqa: E402
from samvd.export.genbank import to_genbank                                   # noqa: E402
from samvd.gui.state import GUI_DEFAULTS, NOT_IN_WINDOW, build_config         # noqa: E402
from samvd.model import Config                                                # noqa: E402
from samvd.parts.payloads import TARGET                                       # noqa: E402
from samvd.parts.programs import PROGRAMS                                     # noqa: E402
from tests.test_gate import good_profile, make_cds, mutate                    # noqa: E402

REF = make_cds(TARGET["aa"])
PAT = mutate(REF, 700)
PROFILE = ("antibody: anti-HMGCR\nck: 6000\nstatin: stopped\nhla-drb1: 11:01\n"
           "biopsy-c5b9: present\naav-nab: 2\nepitope-domain: catalytic\n")


class Temp(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def write(self, name, text):
        path = os.path.join(self.dir, name)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text)
        return path


class Modes(Temp):
    def test_list_exits_clean(self):
        self.assertEqual(main(["--list"]), 0)

    def test_gate_only_builds_nothing(self):
        out = os.path.join(self.dir, "out")
        self.assertEqual(main(["--gate", "--profile", self.write("p.txt", PROFILE),
                               "--out", out]), 0)
        self.assertFalse(os.path.isdir(out))

    def test_gate_rejects_what_the_build_would_reject(self):
        """A dry run that passes where the real run fails is worse than no dry run."""
        self.assertEqual(main(["--gate", "--program", "deletion", "--capsid", "AAV8"]), 2)

    def test_a_full_run_writes_every_format(self):
        out = os.path.join(self.dir, "out")
        code = main(["--program", "tolerance", "--profile", self.write("p.txt", PROFILE),
                     "--patient", self.write("pat.fa", ">p\n" + PAT),
                     "--reference", self.write("ref.fa", ">r\n" + REF),
                     "--out", out])
        self.assertEqual(code, 0)
        written = sorted(f.split(".", 1)[1] for f in os.listdir(out))
        self.assertEqual(written, ["fasta", "gate.txt", "gb", "svg", "txt"])

    def test_strict_fails_on_a_blocked_design(self):
        out = os.path.join(self.dir, "out")
        self.assertEqual(main(["--strict", "--program", "tolerance",
                               "--profile", self.write("p.txt", "antibody: anti-SRP\n"),
                               "--out", out]), 1)

    def test_a_missing_file_is_an_error_not_a_sequence(self):
        self.assertEqual(main(["--gate", "--patient", "no_such_file.fasta"]), 2)

    def test_an_unknown_regimen_is_refused(self):
        self.assertEqual(main(["--regimen", "nonsense"]), 2)

    def test_a_regimen_builds_one_vector_per_arm(self):
        out = os.path.join(self.dir, "out")
        code = main(["--regimen", "delete+tolerise",
                     "--profile", self.write("p.txt", PROFILE),
                     "--patient", self.write("pat.fa", ">p\n" + PAT),
                     "--reference", self.write("ref.fa", ">r\n" + REF),
                     "--out", out])
        self.assertEqual(code, 0)
        stems = {f.split(".")[0] for f in os.listdir(out)}
        self.assertEqual(len(stems), 2)

    def test_example_then_build_from_it(self):
        ex = os.path.join(self.dir, "ex")
        self.assertEqual(main(["--example", ex]), 0)
        code = main(["--program", "tolerance",
                     "--profile", os.path.join(ex, "profile_hmgcr.txt"),
                     "--patient", os.path.join(ex, "hmgcr_patient_window.fasta"),
                     "--reference", os.path.join(ex, "hmgcr_reference.fasta"),
                     "--classify", os.path.join(ex, "classifications.tsv"),
                     "--bins", os.path.join(ex, "bins.tsv"),
                     "--out", os.path.join(self.dir, "out")])
        self.assertEqual(code, 0)


class DetargetDefaults(Temp):
    def test_each_arm_gets_its_own_default(self):
        self.assertEqual(default_detarget("tolerance"), ["miR-142x4"])
        self.assertEqual(default_detarget("shield"), ["miR-122x2"])
        self.assertEqual(default_detarget("deletion"), [])

    def test_a_regimen_does_not_carry_one_arms_default_into_another(self):
        """miR-122 on a tolerance cassette suppresses the only compartment that arm works
        in, so a regimen crossing arms has to re-derive the default."""
        out = os.path.join(self.dir, "out")
        main(["--regimen", "shield+tolerise", "--profile", self.write("p.txt", PROFILE),
              "--out", out])
        tolerance = [f for f in os.listdir(out) if "CDdead" in f and f.endswith(".txt")
                     and not f.endswith(".gate.txt")]
        text = open(os.path.join(out, tolerance[0]), encoding="utf-8").read()
        self.assertIn("miR-142x4", text)
        self.assertNotIn("miR-122", text)

    def test_an_explicit_choice_is_honoured(self):
        args = build_parser().parse_args(["--detarget", "none"])
        self.assertEqual(config_from_args(args).detarget, [])


class Exports(Temp):
    def setUp(self):
        super(Exports, self).setUp()
        self.design = build_design(Config(program="tolerance", profile=good_profile(),
                                          patient_seq=PAT, reference_seq=REF,
                                          detarget=["miR-142x4"]))

    def test_every_file_is_written_and_named_from_the_design(self):
        paths = write_outputs(self.design, self.dir)
        self.assertEqual(len(paths), 5)
        for p in paths:
            self.assertTrue(os.path.getsize(p) > 0, p)

    def test_the_genbank_locus_stays_ascii(self):
        design = build_design(Config(program="tolerance", name="tolerogen-é",
                                     profile=good_profile(), patient_seq=PAT,
                                     reference_seq=REF))
        first = to_genbank(design).splitlines()[0]
        first.encode("ascii")

    def test_the_genbank_records_which_allele_went_in(self):
        text = to_genbank(self.design)
        self.assertIn("Allele delivered: patient", text)

    def test_a_blocked_design_says_so_in_the_genbank(self):
        blocked = build_design(Config(program="tolerance",
                                      profile=good_profile(antibody="anti-SRP")))
        self.assertIn("NOT CLEARED", to_genbank(blocked))

    def test_the_gate_report_carries_the_profile_and_both_rules(self):
        text = to_gate_report(self.design)
        self.assertIn("Patient profile as supplied", text)
        self.assertIn("anti-HMGCR", text)
        self.assertIn("opposite directions", text)

    def test_the_feature_table_covers_the_sequence_exactly(self):
        self.assertEqual(self.design.features[0].start, 1)
        self.assertEqual(self.design.features[-1].end, self.design.total)
        for a, b in zip(self.design.features, self.design.features[1:]):
            self.assertEqual(b.start, a.end + 1)


class WindowParity(unittest.TestCase):
    def test_the_window_resolves_to_the_same_parts_as_the_flags(self):
        """Compared after resolve_parts, not before: the flags leave the payload and capsid
        blank to mean "the arm's default" while the window shows the default itself, and the
        thing that has to agree is what the two resolve to."""
        values = dict(GUI_DEFAULTS, antibody="anti-HMGCR", ck="6000", statin="stopped",
                      hla_drb1="11:01", biopsy_c5b9="present", aav_nab="2",
                      epitope_domain="catalytic", patient=PAT, reference=REF)
        from_window = build_config(values)
        from_flags = config_from_args(build_parser().parse_args([]))
        self.assertEqual(resolve_parts(from_window), resolve_parts(from_flags))

    def test_the_two_paths_agree_on_every_arm(self):
        for program in ("tolerance", "deletion", "shield"):
            window = build_config(dict(GUI_DEFAULTS, program=program,
                                       payload=PROGRAMS[program]["default"],
                                       capsid=PROGRAMS[program]["capsid"],
                                       promoter=PROGRAMS[program]["promoter"]))
            flags = config_from_args(build_parser().parse_args(["--program", program]))
            self.assertEqual(resolve_parts(window), resolve_parts(flags), program)

    def test_an_unknown_window_field_is_rejected(self):
        with self.assertRaises(ValueError):
            build_config({"antibidy": "anti-HMGCR"})

    def test_the_window_gap_is_exactly_the_documented_one(self):
        self.assertEqual(NOT_IN_WINDOW, ("polya", "kozak", "name", "overrides",
                                         "catalytic_start", "regimen", "route",
                                         "titer unit", "profile notes"))

    def test_the_window_reads_a_sequence_or_a_path(self):
        cfg = build_config(dict(GUI_DEFAULTS, patient=PAT))
        self.assertEqual(cfg.patient_seq, PAT)

    def test_a_bad_number_in_the_window_is_reported_not_swallowed(self):
        with self.assertRaises(ValueError):
            build_config(dict(GUI_DEFAULTS, ck="rather high"))

    def test_the_window_normalises_alleles_like_the_profile_reader(self):
        cfg = build_config(dict(GUI_DEFAULTS, hla_drb1="HLA-DRB1*11:01, 03:01"))
        self.assertEqual(cfg.profile.hla_drb1, ["DRB1*11:01", "DRB1*03:01"])


if __name__ == "__main__":
    unittest.main()
