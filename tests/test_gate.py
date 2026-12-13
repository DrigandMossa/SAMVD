"""The gate's decisions, which are the ones worth locking down.

Every test here is a decision that would be invisible if it silently flipped: a vector
aimed at the wrong antigen, a peptide payload cleared for a patient who cannot present it,
a reference allele substituted for a patient's own antigen without the substitution being
reported.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from samvd.model import Config, Profile                                  # noqa: E402
from samvd.parts.payloads import TARGET                                  # noqa: E402
from samvd.patient.gate import run_gate                                  # noqa: E402
from samvd.seqops import CODONS, translate                               # noqa: E402


def make_cds(n_aa, filler="GCT"):
    """A clean synthetic CDS of n_aa residues plus a terminator."""
    return "ATG" + filler * (n_aa - 1) + "TAA"


def mutate(cds, pos, codon="AAA"):
    i = (pos - 1) * 3
    return cds[:i] + codon + cds[i + 3:]


def levels(gate, level):
    return [t for lv, t in gate.findings if lv == level]


def good_profile(**kw):
    base = dict(antibody="anti-HMGCR", ck=5000.0, statin="stopped",
                hla_drb1=["DRB1*11:01"], biopsy_c5b9="present", aav_nab=2.0,
                epitope_domain="catalytic")
    base.update(kw)
    return Profile(**base)


class AntigenMatch(unittest.TestCase):
    def test_anti_srp_refuses_every_antigen_payload(self):
        for payload in ("HMGCR-CD-dead", "HMGCR-CAAR"):
            g = run_gate(Config(profile=good_profile(antibody="anti-SRP")), payload)
            self.assertFalse(g.cleared, payload)
            self.assertTrue(any("SRP54" in t for t in levels(g, "error")), payload)

    def test_seronegative_refuses_tolerance_but_clears_shield(self):
        prof = good_profile(antibody="seronegative")
        self.assertFalse(run_gate(Config(profile=prof), "HMGCR-CD-dead").cleared)
        self.assertTrue(run_gate(Config(profile=prof), "CD59").cleared)

    def test_unknown_serology_is_not_treated_as_permission(self):
        g = run_gate(Config(profile=Profile()), "HMGCR-CD-dead")
        self.assertFalse(g.cleared)

    def test_shield_needs_no_serology(self):
        g = run_gate(Config(profile=Profile(biopsy_c5b9="present", statin="stopped",
                                            ck=3000.0)), "CD59")
        self.assertTrue(g.cleared)
        self.assertEqual(g.tier, "antigen-agnostic")


class AntigenDrive(unittest.TestCase):
    def test_ongoing_statin_blocks_antigen_arms(self):
        g = run_gate(Config(profile=good_profile(statin="ongoing")), "HMGCR-CD-dead")
        self.assertFalse(g.cleared)
        self.assertTrue(any("still being taken" in t for t in levels(g, "error")))

    def test_ongoing_statin_only_warns_for_the_shield(self):
        g = run_gate(Config(profile=good_profile(statin="ongoing")), "CD59")
        self.assertTrue(g.cleared)
        self.assertTrue(any("still being taken" in t for t in levels(g, "warn")))

    def test_unknown_statin_status_warns(self):
        g = run_gate(Config(profile=good_profile(statin="unknown")), "HMGCR-CD-dead")
        self.assertTrue(any("Statin status not supplied" in t for t in levels(g, "warn")))


class Restriction(unittest.TestCase):
    def test_peptide_payload_needs_a_matching_type(self):
        g = run_gate(Config(profile=good_profile(hla_drb1=["DRB1*04:01"])),
                     "HMGCR-epitope-string")
        self.assertFalse(g.cleared)
        self.assertTrue(any("none of the alleles" in t for t in levels(g, "error")))

    def test_peptide_payload_clears_on_a_matching_type(self):
        self.assertTrue(run_gate(Config(profile=good_profile(hla_drb1=["DRB1*07:01"])),
                                 "HMGCR-epitope-string").cleared)

    def test_untyped_patient_blocks_only_the_peptide_payload(self):
        prof = good_profile(hla_drb1=[])
        self.assertFalse(run_gate(Config(profile=prof), "HMGCR-epitope-string").cleared)
        self.assertTrue(run_gate(Config(profile=prof), "HMGCR-CD-dead").cleared)

    def test_hla_is_never_used_to_question_the_diagnosis(self):
        g = run_gate(Config(profile=good_profile(hla_drb1=["DRB1*08:03"])), "HMGCR-CD-dead")
        self.assertTrue(g.cleared)
        self.assertTrue(any("does not contradict" in t for t in levels(g, "info")))


class EffectorStep(unittest.TestCase):
    def test_absent_c5b9_refuses_the_shield(self):
        g = run_gate(Config(profile=good_profile(biopsy_c5b9="absent")), "CD59")
        self.assertFalse(g.cleared)

    def test_unstained_biopsy_warns_rather_than_clearing_quietly(self):
        g = run_gate(Config(profile=good_profile(biopsy_c5b9="not-done")), "CD59")
        self.assertTrue(g.cleared)
        self.assertTrue(any("C5b-9" in t for t in levels(g, "warn")))

    def test_biopsy_is_not_asked_of_the_antigen_arms(self):
        g = run_gate(Config(profile=good_profile(biopsy_c5b9="absent")), "HMGCR-CD-dead")
        self.assertTrue(g.cleared)


class Delivery(unittest.TestCase):
    def test_high_nab_blocks_an_in_vivo_arm(self):
        g = run_gate(Config(profile=good_profile(aav_nab=40.0)), "HMGCR-CD-dead")
        self.assertFalse(g.cleared)

    def test_nab_is_irrelevant_to_the_ex_vivo_arm(self):
        g = run_gate(Config(profile=good_profile(aav_nab=40.0)), "HMGCR-CAAR")
        self.assertTrue(g.cleared)

    def test_missing_nab_warns(self):
        g = run_gate(Config(profile=good_profile(aav_nab=None)), "HMGCR-CD-dead")
        self.assertTrue(any("neutralising antibody titre" in t for t in levels(g, "warn")))


class RefusedPayload(unittest.TestCase):
    def test_live_active_site_is_refused(self):
        g = run_gate(Config(profile=good_profile()), "HMGCR-CD-active")
        self.assertFalse(g.cleared)
        self.assertTrue(any("live HMGCR active site" in t for t in levels(g, "error")))


class EpitopeCoverage(unittest.TestCase):
    def test_membrane_epitope_refuses_a_catalytic_window(self):
        g = run_gate(Config(profile=good_profile(epitope_domain="membrane")), "HMGCR-CD-dead")
        self.assertFalse(g.cleared)
        self.assertTrue(any("does not contain the epitope" in t for t in levels(g, "error")))

    def test_unmapped_epitope_warns_and_names_the_assumption(self):
        g = run_gate(Config(profile=good_profile(epitope_domain="unmapped")), "HMGCR-CD-dead")
        self.assertTrue(g.cleared)
        self.assertTrue(any("not been epitope-mapped" in t for t in levels(g, "warn")))


class IdentityRule(unittest.TestCase):
    """An antigen payload prefers the patient's own allele, and classification does not
    gate it: there is no function for an unproven variant to compromise."""

    def setUp(self):
        self.ref = make_cds(TARGET["aa"])
        self.inside = mutate(self.ref, 700)          # inside 460-888
        self.outside = mutate(self.ref, 100)         # membrane region

    def test_unclassified_variant_inside_the_window_still_uses_the_patient_allele(self):
        g = run_gate(Config(profile=good_profile(), patient_seq=self.inside,
                            reference_seq=self.ref), "HMGCR-CD-dead")
        self.assertEqual(g.allele, "patient")
        self.assertTrue(g.cleared)
        self.assertEqual([v.pos for v in g.epitope], [700])

    def test_identical_sequences_use_the_reference_and_say_why(self):
        g = run_gate(Config(profile=good_profile(), patient_seq=self.ref,
                            reference_seq=self.ref), "HMGCR-CD-dead")
        self.assertEqual(g.allele, "reference")
        self.assertTrue(any("nothing private to carry" in t for t in levels(g, "info")))

    def test_variant_outside_the_window_needs_no_bespoke_campaign(self):
        g = run_gate(Config(profile=good_profile(), patient_seq=self.outside,
                            reference_seq=self.ref), "HMGCR-CD-dead")
        self.assertEqual(g.allele, "patient")
        self.assertEqual(g.epitope, [])
        self.assertTrue(any("outside the epitope window" in t for t in levels(g, "info")))

    def test_missing_patient_sequence_is_a_gap_not_a_default(self):
        g = run_gate(Config(profile=good_profile()), "HMGCR-CD-dead")
        self.assertEqual(g.allele, "reference")
        self.assertTrue(any("real gap rather than a neutral default" in t
                            for t in levels(g, "warn")))

    def test_patient_without_reference_cannot_place_the_allele(self):
        g = run_gate(Config(profile=good_profile(), patient_seq=self.inside), "HMGCR-CD-dead")
        self.assertEqual(g.allele, "reference")
        self.assertTrue(any("without --reference" in t for t in levels(g, "error")))

    def test_length_difference_is_not_aligned_across(self):
        short = make_cds(TARGET["aa"] - 1)
        g = run_gate(Config(profile=good_profile(), patient_seq=short,
                            reference_seq=self.ref), "HMGCR-CD-dead")
        self.assertEqual(g.allele, "reference")
        self.assertTrue(any("length difference" in t for t in levels(g, "error")))

    def test_bin_match_avoids_a_bespoke_campaign(self):
        label = "%s700K" % translate(self.ref)[699]
        g = run_gate(Config(profile=good_profile(), patient_seq=self.inside,
                            reference_seq=self.ref, bins={"BIN-01": [label]}), "HMGCR-CD-dead")
        self.assertEqual(g.bin_id, "BIN-01")


class FunctionRule(unittest.TestCase):
    """A payload that has to work takes the augmentation rule unchanged."""

    def setUp(self):
        from samvd.parts.payloads import PAYLOADS
        self.ref = make_cds(PAYLOADS["CD59"]["aa"])
        self.pat = mutate(self.ref, 40)
        self.label = "%s40K" % translate(self.ref)[39]

    def test_unclassified_variant_falls_back_to_the_reference(self):
        g = run_gate(Config(profile=good_profile(), patient_seq=self.pat,
                            reference_seq=self.ref), "CD59")
        self.assertEqual(g.allele, "reference")

    def test_benign_variant_clears_the_patient_allele(self):
        g = run_gate(Config(profile=good_profile(), patient_seq=self.pat,
                            reference_seq=self.ref,
                            classifications={self.label: "benign"}), "CD59")
        self.assertEqual(g.allele, "patient")

    def test_pathogenic_variant_is_an_error_not_a_warning(self):
        g = run_gate(Config(profile=good_profile(), patient_seq=self.pat,
                            reference_seq=self.ref,
                            classifications={self.label: "pathogenic"}), "CD59")
        self.assertEqual(g.allele, "reference")
        self.assertTrue(any(self.label in t for t in levels(g, "error")))

    def test_the_two_rules_disagree_on_the_same_evidence(self):
        """The same unclassified variant: carried by an antigen payload, excluded by a
        functional one. If this ever agrees, one of the rules has been lost."""
        hmgcr_ref = make_cds(TARGET["aa"])
        antigen = run_gate(Config(profile=good_profile(), patient_seq=mutate(hmgcr_ref, 700),
                                  reference_seq=hmgcr_ref), "HMGCR-CD-dead")
        func = run_gate(Config(profile=good_profile(), patient_seq=self.pat,
                               reference_seq=self.ref), "CD59")
        self.assertEqual((antigen.allele, func.allele), ("patient", "reference"))


class Timeline(unittest.TestCase):
    def test_tolerance_states_what_it_cannot_do(self):
        g = run_gate(Config(profile=good_profile()), "HMGCR-CD-dead")
        self.assertTrue(any("half-life" in t for t in levels(g, "warn")))

    def test_shield_warns_against_using_titre_as_its_endpoint(self):
        g = run_gate(Config(profile=good_profile()), "CD59")
        self.assertTrue(any("titre is not" in t for t in levels(g, "info")))

    def test_missing_ck_warns(self):
        g = run_gate(Config(profile=good_profile(ck=None)), "HMGCR-CD-dead")
        self.assertTrue(any("creatine kinase" in t.lower() for t in levels(g, "warn")))


class RegionOverride(unittest.TestCase):
    def test_out_of_range_catalytic_start_is_rejected(self):
        with self.assertRaises(ValueError):
            run_gate(Config(profile=good_profile()), "HMGCR-CD-dead", catalytic_start=9999)
        with self.assertRaises(ValueError):
            run_gate(Config(profile=good_profile()), "HMGCR-CD-dead", catalytic_start=-5)

    def test_moving_the_boundary_moves_the_window(self):
        ref = make_cds(TARGET["aa"])
        pat = mutate(ref, 400)                 # linker: outside the default window
        default = run_gate(Config(profile=good_profile(), patient_seq=pat,
                                  reference_seq=ref), "HMGCR-CD-dead")
        moved = run_gate(Config(profile=good_profile(), patient_seq=pat, reference_seq=ref),
                         "HMGCR-CD-dead", catalytic_start=350)
        self.assertEqual(default.epitope, [])
        self.assertEqual([v.pos for v in moved.epitope], [400])


class AfterTheDose(unittest.TestCase):
    """The entry gate says whether the vector arrives. These say whether it worked."""

    def test_each_arm_carries_a_monitoring_frame_and_its_own_failure_reading(self):
        for payload, arm in (("HMGCR-CD-dead", "tolerance"), ("HMGCR-CAAR", "deletion"),
                             ("CD55-CD59", "shield")):
            g = run_gate(Config(profile=good_profile()), payload)
            text = " ".join(t for _lv, t in g.findings)
            self.assertIn("Monitoring after dosing", text, arm)
            self.assertIn("counts as failed when", text, arm)

    def test_the_tolerance_arm_watches_for_priming_against_the_patients_own_baseline(self):
        g = run_gate(Config(profile=good_profile()), "HMGCR-CD-dead")
        failure = [t for t in levels(g, "warn") if "counts as failed" in t]
        self.assertTrue(failure)
        self.assertIn("pre-dose baseline", failure[0])
        self.assertIn("same assay", failure[0])

    def test_the_shield_arm_does_not_use_titre_as_its_endpoint(self):
        g = run_gate(Config(profile=good_profile()), "CD55-CD59")
        monitoring = [t for t in levels(g, "info") if "Monitoring after dosing" in t]
        self.assertTrue(monitoring)
        self.assertNotIn("anti-HMGCR titre", monitoring[0])


class Reversibility(unittest.TestCase):
    """The three arms are offered as parallel choices and are not parallel here."""

    def test_the_two_arms_that_cannot_be_undone_say_so_as_a_warning(self):
        for payload in ("HMGCR-CD-dead", "HMGCR-CAAR"):
            g = run_gate(Config(profile=good_profile()), payload)
            said = [t for t in levels(g, "warn") if t.startswith("Reversibility:")]
            self.assertTrue(said, payload)

    def test_the_shield_arm_says_it_stops_when_you_stop(self):
        g = run_gate(Config(profile=good_profile()), "CD55-CD59")
        said = [t for t in levels(g, "info") if t.startswith("Reversibility:")]
        self.assertTrue(said)
        self.assertIn("stops when you stop", said[0])


class TheInstructionNoArmAddresses(unittest.TestCase):
    def test_antigen_availability_is_in_the_decision_trail_of_every_design(self):
        for payload in ("HMGCR-CD-dead", "HMGCR-CAAR", "CD55-CD59"):
            g = run_gate(Config(profile=good_profile()), payload)
            said = [t for t in levels(g, "warn")
                    if "Antigen availability is not addressed" in t]
            self.assertTrue(said, payload)


class MembraneRulePerArm(unittest.TestCase):
    """Stated once, the rule reads as if it only applies to the first arm."""

    def test_the_reason_differs_between_the_tolerance_and_deletion_arms(self):
        tol = run_gate(Config(profile=good_profile()), "HMGCR-CD-dead")
        dele = run_gate(Config(profile=good_profile()), "HMGCR-CAAR")
        t = next(x for x in levels(tol, "info") if "wrong window" in x)
        d = next(x for x in levels(dele, "info") if "wrong window" in x)
        self.assertNotEqual(t, d)
        self.assertIn("re-educates", t)
        self.assertIn("on purpose", d)


class AlleleCohorts(unittest.TestCase):
    def test_a_risk_allele_is_reported_with_the_population_and_its_citation(self):
        g = run_gate(Config(profile=good_profile(hla_drb1=["DRB1*11:01"])), "CD55-CD59")
        said = next(t for t in levels(g, "info") if t.startswith("DRB1*11:01"))
        self.assertIn("European-American", said)
        self.assertIn("22422616", said)

    def test_an_allele_with_no_traced_cohort_says_untraced(self):
        g = run_gate(Config(profile=good_profile(hla_drb1=["DRB1*07:01"])), "CD55-CD59")
        said = next(t for t in levels(g, "info") if t.startswith("DRB1*07:01"))
        self.assertIn("untraced", said)


class StatinReExposure(unittest.TestCase):
    def test_the_tolerance_arm_answers_the_question_instead_of_leaving_it_open(self):
        g = run_gate(Config(profile=good_profile()), "HMGCR-CD-dead")
        said = [t for t in levels(g, "info") if t.startswith("Statin re-exposure.")]
        self.assertTrue(said)
        self.assertIn("not an endpoint of this design", said[0])

    def test_the_other_arms_do_not_raise_it(self):
        g = run_gate(Config(profile=good_profile()), "CD55-CD59")
        self.assertFalse([t for _lv, t in g.findings if t.startswith("Statin re-exposure.")])


if __name__ == "__main__":
    unittest.main()
