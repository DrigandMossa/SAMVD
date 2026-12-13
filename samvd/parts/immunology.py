"""The immunology of statin-associated autoimmune myopathy, as data the gate can read.

Anti-HMGCR immune-mediated necrotizing myopathy is one disease with four separable
instructions, and the designer treats them as four separable targets:

  1. ANTIGEN AVAILABILITY.  Statins upregulate HMGCR, and regenerating myofibres express
     it most strongly, so the damage itself raises the antigen that drives the damage.
     Withdrawing the statin removes the initiating push but not the loop.
  2. THE CD4 INSTRUCTION.  The HMGCR-specific helper response is HLA class II restricted,
     with HLA-DRB1*11:01 the dominant risk allele [drb1_1101].  This is the instruction a
     tolerogenic vector rewrites, and the allele decides which peptides a tolerogen must
     contain.
  3. THE B-CELL INSTRUCTION.  Anti-HMGCR IgG is pathogenic rather than incidental: patient
     IgG transferred into mice produces weakness [passive_transfer], and titre tracks
     creatine kinase and strength.  This is the instruction a chimeric autoantibody
     receptor deletes.
  4. THE EFFECTOR STEP.  Complement does the killing: C5b-9 is deposited on the sarcolemma
     of fibres that are not yet necrotic, and the passive-transfer weakness is
     complement-dependent.  This is the step a sarcolemmal complement brake blocks.

Rewriting instruction 2 is the only one of the four that is durable, and the only one that
leaves the rest of the immune system alone.  It is also the slowest, which is why the
regimens in parts/programs.py pair it with something that acts on 3 or 4.

A claim in square brackets above is a key in REFERENCES below.  A claim this library has
not traced to a paper carries "untraced" rather than a plausible-looking source, in the
same way a sequence element exports as N rather than as an invented sequence.

ALL RESIDUE NUMBERS AND ALLELE ASSOCIATIONS HERE ARE LIBRARY DEFAULTS, not findings about
any patient.  Confirm each against the RefSeq record and the current literature before any
use beyond design, and supply this patient's own serology, HLA type and epitope mapping as
input rather than relying on these defaults.
"""

# ---------------------------------------------------------------------------
# Sources.  key -> (short label used in text, full citation, PMID or None)
# ---------------------------------------------------------------------------
REFERENCES = {
    "passive_transfer": (
        "Bergua et al. 2019",
        "In vivo pathogenicity of IgG from patients with anti-SRP or anti-HMGCR "
        "autoantibodies in immune-mediated necrotising myopathy. Annals of the Rheumatic "
        "Diseases 2019;78(1):131. First published 11 October 2018.",
        "30309969"),
    "drb1_1101": (
        "Mammen et al. 2012",
        "Mammen AL, Gaudet D, Brisson D, Christopher-Stine L, Lloyd TE, Leffell MS, "
        "Zachary AA. Increased frequency of DRB1*11:01 in anti-HMG-CoA "
        "reductase-associated autoimmune myopathy. Arthritis Care & Research (Hoboken) "
        "2012;64(8):1233-1237.",
        "22422616"),
}


def source(key: str) -> str:
    """The short label for a claim with its PMID, for use inside a sentence."""
    label, _full, pmid = REFERENCES[key]
    return "%s, PMID %s" % (label, pmid) if pmid else label

# ---------------------------------------------------------------------------
# Autoantibody specificities.  The payload catalogue is built for HMGCR; a patient whose
# serology names a different antigen needs a different tolerogen, and the gate says so
# rather than building an HMGCR vector for an anti-SRP patient.
# ---------------------------------------------------------------------------
ANTIBODIES = {
    "anti-HMGCR": dict(
        antigen="HMGCR", statin_linked=True,
        note="Defines statin-associated autoimmune myopathy. Titre tracks creatine kinase "
             "and strength, and falls with treatment response, so it is a usable "
             "pharmacodynamic readout as well as a diagnostic."),
    "anti-SRP": dict(
        antigen="SRP54", statin_linked=False,
        note="The other seropositive necrotizing myopathy. Clinically more severe, not "
             "statin-associated, and a different antigen: no payload in this catalogue "
             "fits it. A tolerogen would have to be built against SRP54."),
    "seronegative": dict(
        antigen="", statin_linked=False,
        note="Necrotizing myopathy with neither antibody. There is no identified antigen, "
             "so neither tolerance nor B-cell deletion has a target. The complement brake "
             "is the only arm here that does not need to know the antigen. Repeat the "
             "serology first: a low titre can be missed by some assays, and malignancy "
             "screening belongs in this group's workup."),
    "unknown": dict(
        antigen="", statin_linked=False,
        note="Serology not supplied. The antigen-specific arms are not designed blind."),
}

# ---------------------------------------------------------------------------
# HLA class II.  DRB1*11:01 carries the dominant association with anti-HMGCR myopathy in
# white and black patients, with DRB1*07:01 reported in non-statin-exposed and paediatric
# cases.  DRB1*08:03 is the anti-SRP association and is listed so the gate can tell a
# patient whose type points away from the HMGCR response.
#
# HLA IS NOT A DIAGNOSTIC CRITERION and this tool never treats it as one: the diagnosis
# rests on serology, creatine kinase and biopsy.  The type is read for one narrow purpose,
# which is deciding whether a peptide tolerogen's peptides can be presented at all in this
# patient.
#
# Each allele carries the population its association was reported in, because a risk allele
# without its cohort is not a usable fact: an association found in one population says
# nothing about a patient from another, and a peptide concatemer is a bet on restriction.
# ---------------------------------------------------------------------------
RISK_ALLELES = {
    "DRB1*11:01": dict(antigen="HMGCR", strength="dominant",
                       population="European-American and African-American cohorts",
                       ref="drb1_1101",
                       note="Dominant risk allele for anti-HMGCR myopathy; reported odds "
                            "ratios are large but it is neither necessary nor sufficient."),
    "DRB1*07:01": dict(antigen="HMGCR", strength="secondary",
                       population="untraced: this library has no citation for the cohort",
                       ref=None,
                       note="Reported in anti-HMGCR myopathy without statin exposure and "
                            "in paediatric cases. Check the cohort before relying on it."),
    "DRB1*08:03": dict(antigen="SRP54", strength="dominant",
                       population="Japanese cohorts",
                       ref=None,
                       note="Associated with anti-SRP myopathy. Points away from an "
                            "HMGCR-directed design."),
}

# Alleles whose presentation of the stocked peptide concatemer is the design assumption.
# A concatemer is a bet on restriction; the full catalytic domain is not, because the
# patient's own antigen-presenting cells cut it into whatever their own class II can hold.
CONCATEMER_RESTRICTION = ["DRB1*11:01", "DRB1*07:01"]

# ---------------------------------------------------------------------------
# Effector step.  The shield arm only makes sense where complement is doing the damage.
# ---------------------------------------------------------------------------
COMPLEMENT_EVIDENCE = {
    "present": ("info", "Sarcolemmal C5b-9 on non-necrotic fibres is the biopsy finding "
                        "the complement brake is aimed at. The effector step is confirmed "
                        "in this patient."),
    "absent": ("error", "The biopsy records no sarcolemmal C5b-9. A complement brake has "
                        "nothing to brake: either the effector mechanism here is not "
                        "membrane-attack-complex deposition, or the biopsy was taken from "
                        "an uninvolved region. Review the biopsy before choosing this arm."),
    "not-done": ("warn", "No complement immunohistochemistry on record. The shield arm "
                         "rests entirely on C5b-9 being the effector step in this patient, "
                         "and that is a stain, not an inference. Request it."),
}

# ---------------------------------------------------------------------------
# Thresholds.  Round numbers chosen to flag, never to diagnose or to dose.
# ---------------------------------------------------------------------------
CK_ACTIVE = 1000.0          # U/L; above this the disease is treated as active
CK_VERY_HIGH = 10000.0      # U/L; typical of untreated anti-HMGCR myopathy
AAV_NAB_PERMISSIVE = 5.0    # titre at or below which systemic AAV is usually attempted
IGG_HALF_LIFE_DAYS = 21     # why tolerance cannot clear antibody already in circulation

# Fold rise in anti-HMGCR titre over this patient's own pre-dose baseline that counts as
# priming rather than noise.  Relative, not absolute, because assays are not comparable to
# each other and the baseline is the only figure measured in the same assay as the
# follow-up.  A flagging convention, not a diagnostic threshold.
PRIMING_FOLD_RISE = 2.0
PRIMING_CONFIRM_WEEKS = 4   # a single rise is repeated before it counts

# ---------------------------------------------------------------------------
# What to measure after the dose, not only before it.
#
# The gate checks the anti-AAV titre at entry, which answers whether the vector arrives.
# It does not answer the question that decides whether a tolerogenic arm worked, because
# the predictable failure of liver-directed tolerance is the opposite of tolerance:
# priming, seen as a rising anti-HMGCR titre after the dose.  An arm with no schedule for
# detecting its own failure mode cannot be said to have succeeded either.
#
# Weeks are from the dose.  They are a monitoring frame, not a protocol.
# ---------------------------------------------------------------------------
MONITORING = {
    "tolerance": dict(
        measure=["anti-HMGCR titre, in the same assay as the baseline",
                 "creatine kinase",
                 "anti-AAV8 neutralising titre (it rises after dosing and closes re-dosing)",
                 "liver enzymes, for the transgene-directed response the liver route invites"],
        weeks=[2, 4, 8, 12, 24, 52],
        failure="Anti-HMGCR titre at or above %.0f times the pre-dose baseline, confirmed "
                "on a second sample at least %d weeks later, in the same assay. That is "
                "priming, which is this arm failing in its own characteristic direction "
                "rather than simply not working: stop treating the arm as pending and "
                "review it."
                % (PRIMING_FOLD_RISE, PRIMING_CONFIRM_WEEKS),
        note="Titre falling with creatine kinase is the arm working. Titre flat with "
             "creatine kinase falling means something else is helping. Titre rising is the "
             "failure to look for."),
    "deletion": dict(
        measure=["anti-HMGCR titre", "creatine kinase", "B-cell counts and recovery",
                 "receptor-bearing cell persistence"],
        weeks=[2, 4, 8, 12, 24, 52],
        failure="Titre not falling by week 12, once immunoglobulin half-life has had time "
                "to act, with B cells depleted. That points at long-lived plasma cells "
                "this receptor cannot reach, not at a failed infusion.",
        note="Expect a gap of weeks between depletion and any fall in titre, set by "
             "immunoglobulin half-life (about %d days) rather than by the vector."
             % IGG_HALF_LIFE_DAYS),
    "shield": dict(
        measure=["creatine kinase", "strength"],
        weeks=[2, 4, 8, 12, 24],
        failure="Creatine kinase and strength not improving while the regulator is "
                "expressed. The autoantibody is untouched by design, so titre says nothing "
                "about this arm either way.",
        note="Titre is not an endpoint here and should not be used to judge this arm."),
}

# ---------------------------------------------------------------------------
# May a patient on a working tolerance arm take a statin again?
#
# The gate requires the statin be stopped before any arm, and the README stopped there.
# Re-exposure is the only clinical reason to tolerise rather than shield, so the question
# deserves an answer even when the answer is "not an endpoint of this design".
# ---------------------------------------------------------------------------
RE_EXPOSURE = (
    "Whether a statin can be resumed on a working tolerance arm is not an endpoint of this "
    "design, and nothing here supports resuming one. The honest position is that the arm "
    "is built to stop the response, not to license the exposure that started it: a statin "
    "upregulates the antigen, so re-exposure is the hardest test tolerance could be put "
    "to, and it would have to be studied deliberately rather than assumed from a falling "
    "titre. Where lipid lowering is still needed, the non-statin agents do not carry this "
    "association. If re-exposure is the goal, say so in the protocol and design the "
    "challenge, because it changes what the arm has to prove.")
