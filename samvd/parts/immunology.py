"""The immunology of statin-associated autoimmune myopathy, as data the gate can read.

Anti-HMGCR immune-mediated necrotizing myopathy is one disease with four separable
instructions, and the designer treats them as four separable targets:

  1. ANTIGEN AVAILABILITY.  Statins upregulate HMGCR, and regenerating myofibres express
     it most strongly, so the damage itself raises the antigen that drives the damage.
     Withdrawing the statin removes the initiating push but not the loop.
  2. THE CD4 INSTRUCTION.  The HMGCR-specific helper response is HLA class II restricted,
     with HLA-DRB1*11:01 the dominant risk allele.  This is the instruction a tolerogenic
     vector rewrites, and the allele decides which peptides a tolerogen must contain.
  3. THE B-CELL INSTRUCTION.  Anti-HMGCR IgG is pathogenic rather than incidental: patient
     IgG transferred into mice produces weakness, and titre tracks creatine kinase and
     strength.  This is the instruction a chimeric autoantibody receptor deletes.
  4. THE EFFECTOR STEP.  Complement does the killing: C5b-9 is deposited on the sarcolemma
     of fibres that are not yet necrotic, and the passive-transfer weakness is
     complement-dependent.  This is the step a sarcolemmal complement brake blocks.

Rewriting instruction 2 is the only one of the four that is durable, and the only one that
leaves the rest of the immune system alone.  It is also the slowest, which is why the
regimens in parts/programs.py pair it with something that acts on 3 or 4.

ALL RESIDUE NUMBERS AND ALLELE ASSOCIATIONS HERE ARE LIBRARY DEFAULTS, not findings about
any patient.  Confirm each against the RefSeq record and the current literature before any
use beyond design, and supply this patient's own serology, HLA type and epitope mapping as
input rather than relying on these defaults.
"""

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
# ---------------------------------------------------------------------------
RISK_ALLELES = {
    "DRB1*11:01": dict(antigen="HMGCR", strength="dominant",
                       note="Dominant risk allele for anti-HMGCR myopathy; reported odds "
                            "ratios are large but it is neither necessary nor sufficient."),
    "DRB1*07:01": dict(antigen="HMGCR", strength="secondary",
                       note="Reported in anti-HMGCR myopathy without statin exposure and "
                            "in paediatric cases."),
    "DRB1*08:03": dict(antigen="SRP54", strength="dominant",
                       note="Associated with anti-SRP myopathy, chiefly in Japanese "
                            "cohorts. Points away from an HMGCR-directed design."),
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
