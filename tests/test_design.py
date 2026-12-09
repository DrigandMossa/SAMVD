"""Cassette assembly: the window cut, the inactivation, the backbones, the capacity."""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from samvd.design.builder import build_design, cut_window, resolve_parts   # noqa: E402
from samvd.model import Config                                            # noqa: E402
from samvd.parts.payloads import PAYLOADS, TARGET                         # noqa: E402
from samvd.seqops import translate                                        # noqa: E402
from tests.test_gate import good_profile, make_cds, mutate                # noqa: E402

REF = make_cds(TARGET["aa"])


def ids(design):
    return [f.id for f in design.features]


def feature(design, fid):
    return next(f for f in design.features if f.id == fid)


def texts(design, level):
    return [t for lv, t in design.messages if lv == level]


def cfg(**kw):
    base = dict(profile=good_profile(), patient_seq=REF, reference_seq=REF)
    base.update(kw)
    return Config(**base)


class WindowCut(unittest.TestCase):
    def test_the_construct_carries_the_window_not_the_gene(self):
        d = build_design(cfg(program="tolerance", payload="HMGCR-CD-dead"))
        self.assertEqual(feature(d, "goi").length, (888 - 460 + 1) * 3)

    def test_short_input_is_refused_rather_than_truncated(self):
        with self.assertRaises(ValueError) as cm:
            cut_window(make_cds(500), (460, 888))
        self.assertIn("too short", str(cm.exception))

    def test_window_label_counts_residues_not_codons(self):
        _, note = cut_window(REF, (460, 888))
        self.assertEqual(note, "residues 460-888 of 888")

    def test_a_cut_fragment_gets_its_own_start_codon(self):
        d = build_design(cfg(program="tolerance", payload="HMGCR-CD-dead"))
        self.assertIn("start", ids(d))
        self.assertEqual(feature(d, "start").seq, "ATG")

    def test_a_construct_behind_a_signal_peptide_gets_no_extra_start(self):
        d = build_design(cfg(program="deletion", payload="HMGCR-CAAR"))
        self.assertNotIn("start", ids(d))
        self.assertIn("lead", ids(d))


class Inactivation(unittest.TestCase):
    def test_the_tolerogen_leaves_the_liver_with_a_dead_active_site(self):
        d = build_design(cfg(program="tolerance", payload="HMGCR-CD-dead"))
        protein = translate(feature(d, "goi").seq, stop_at_stop=False)
        for pos in TARGET["active_site"]:
            self.assertEqual(protein[pos - 460], "A", "residue %d" % pos)
        self.assertTrue(any("Active site destroyed" in t for t in texts(d, "info")))

    def test_the_receptor_keeps_its_native_displayed_domain(self):
        d = build_design(cfg(program="deletion", payload="HMGCR-CAAR"))
        protein = translate(feature(d, "goi").seq, stop_at_stop=False)
        reference = translate(REF)[459:888]
        self.assertEqual(protein, reference)
        self.assertTrue(any("keeps its native active site" in t for t in texts(d, "info")))

    def test_inactivation_follows_a_moved_window(self):
        d = build_design(cfg(program="tolerance", payload="HMGCR-CD-dead"), catalytic_start=400)
        protein = translate(feature(d, "goi").seq, stop_at_stop=False)
        self.assertEqual(protein[559 - 400], "A")


class Backbones(unittest.TestCase):
    def test_the_antigen_arms_use_different_backbones(self):
        tol = build_design(cfg(program="tolerance"))
        dele = build_design(cfg(program="deletion"))
        self.assertEqual((tol.backbone, dele.backbone), ("aav", "lenti"))
        self.assertIn("itr5", ids(tol))
        self.assertIn("ltr5", ids(dele))
        self.assertIn("psi", ids(dele))

    def test_a_capsid_from_the_wrong_backbone_is_refused(self):
        with self.assertRaises(ValueError) as cm:
            resolve_parts(cfg(program="deletion", capsid="AAV8"))
        self.assertIn("Choose from", str(cm.exception))

    def test_a_payload_from_the_wrong_arm_is_refused(self):
        with self.assertRaises(ValueError):
            resolve_parts(cfg(program="tolerance", payload="CD59"))

    def test_self_complementary_on_a_lentivirus_is_called_out(self):
        d = build_design(cfg(program="deletion", sc=True))
        self.assertTrue(any("AAV property" in t for t in texts(d, "warn")))


class CompartmentChecks(unittest.TestCase):
    def test_liver_detargeting_on_the_tolerance_arm_is_an_error(self):
        d = build_design(cfg(program="tolerance", detarget=["miR-122x2"]))
        self.assertTrue(any("entire mechanism" in t for t in texts(d, "error")))

    def test_missing_immune_detargeting_on_the_tolerance_arm_warns(self):
        d = build_design(cfg(program="tolerance", detarget=[]))
        self.assertTrue(any("miR-142" in t for t in texts(d, "warn")))

    def test_a_non_liver_promoter_on_the_tolerance_arm_warns(self):
        d = build_design(cfg(program="tolerance", promoter="CMV"))
        self.assertTrue(any("prime instead of tolerise" in t for t in texts(d, "warn")))

    def test_a_non_muscle_promoter_on_the_shield_arm_warns(self):
        d = build_design(cfg(program="shield", payload="CD59", promoter="CMV",
                             patient_seq="", reference_seq=""))
        self.assertTrue(any("sarcolemma" in t for t in texts(d, "warn")))

    def test_the_deletion_arm_must_be_ex_vivo(self):
        d = build_design(cfg(program="deletion", route="in-vivo"))
        self.assertTrue(any("ex vivo T-cell product" in t for t in texts(d, "error")))


class Capacity(unittest.TestCase):
    def test_the_tolerance_cassette_fits_aav_with_headroom(self):
        d = build_design(cfg(program="tolerance"))
        cassette = sum(f.length for f in d.features if f.in_cassette)
        self.assertLess(cassette, 4400)
        self.assertTrue(any("spare" in t for t in texts(d, "info")))

    def test_self_complementary_capacity_is_enforced(self):
        """The lead cassette fits a self-complementary genome; the Fc fusion does not, and
        the extra 700 bp of fusion partner is exactly what the halved budget cannot take."""
        lead = build_design(cfg(program="tolerance", payload="HMGCR-CD-dead", sc=True))
        self.assertFalse([t for t in texts(lead, "error") if "packaging limit" in t])
        fused = build_design(cfg(program="tolerance", payload="HMGCR-CD-Fc", sc=True))
        self.assertTrue(any("above the self-complementary" in t for t in texts(fused, "error")))

    def test_the_receptor_fits_a_lentivirus(self):
        d = build_design(cfg(program="deletion"))
        self.assertFalse(texts(d, "error"))


class NotCleared(unittest.TestCase):
    def test_a_blocked_design_is_still_laid_out_but_marked(self):
        d = build_design(cfg(profile=good_profile(antibody="anti-SRP")))
        self.assertFalse(d.gate.cleared)
        self.assertTrue(d.features)
        self.assertTrue(any("not a design to take forward" in t for t in texts(d, "error")))


class Overrides(unittest.TestCase):
    def test_a_supplied_construct_replaces_the_cut(self):
        seq = "ATG" + "GCT" * 20 + "TAA"
        d = build_design(cfg(program="tolerance", overrides={"goi": seq}))
        self.assertEqual(feature(d, "goi").seq, seq)
        self.assertNotIn("start", ids(d))

    def test_a_built_in_element_cannot_be_overridden(self):
        with self.assertRaises(ValueError):
            build_design(cfg(program="tolerance", overrides={"kozak": "ACGT"}))

    def test_an_unknown_element_id_is_refused(self):
        with self.assertRaises(ValueError):
            build_design(cfg(program="tolerance", overrides={"nosuch": "ACGT"}))

    def test_an_empty_override_is_refused(self):
        with self.assertRaises(ValueError):
            build_design(cfg(program="tolerance", overrides={"goi": "zzz"}))


class Naming(unittest.TestCase):
    def test_the_generated_name_records_the_allele(self):
        patient = build_design(cfg(program="tolerance", patient_seq=mutate(REF, 700)))
        self.assertTrue(patient.name.endswith("-pt"), patient.name)
        reference = build_design(cfg(program="tolerance", patient_seq="", reference_seq=REF))
        self.assertTrue(reference.name.endswith("-ref"), reference.name)

    def test_every_payload_builds(self):
        for key, p in PAYLOADS.items():
            d = build_design(cfg(program=p["arm"], payload=key, capsid="", promoter=None,
                                 detarget=[]))
            self.assertTrue(d.seq, key)
            self.assertEqual(len(d.seq), d.features[-1].end, key)


if __name__ == "__main__":
    unittest.main()
