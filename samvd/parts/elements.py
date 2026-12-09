"""Vector element catalogue: backbones, capsids, promoters, detargeting and their lengths.

Lengths are typical values in base pairs.  Elements without a built-in sequence are written
as runs of N until the user supplies a verified sequence with --override.

Two backbones, because the arms need different ones: AAV for the in-vivo tolerance and
shield vectors, lentivirus for the ex-vivo receptor.  Each arm declares its own in
parts/programs.py, so the vector is a consequence of the arm rather than a free choice.
"""

BACKBONES = {
    "aav": dict(name="recombinant AAV", limit=4700, warn=4400, sc_limit=2400),
    "lenti": dict(name="self-inactivating lentivirus", limit=8000, warn=7000, sc_limit=0),
}

# Capsid (AAV) or envelope (lentivirus).  Neither is part of the packaged genome, so
# neither has a length.  tissue: what this choice is for.
CAPSIDS = {
    "AAV8": dict(tissue="liver", backbone="aav", route="IV",
                 note="The default for liver-directed expression and the capsid most of the "
                      "hepatic tolerance work used. Pre-existing neutralising antibodies "
                      "are common in adults, so screen serology before dosing."),
    "AAV5": dict(tissue="liver", backbone="aav", route="IV",
                 note="Lower seroprevalence of neutralising antibodies than AAV8 in most "
                      "surveys; a reasonable second choice where AAV8 serology excludes."),
    "LK03": dict(tissue="liver", backbone="aav", route="IV",
                 note="Shuffled capsid selected on human hepatocytes, so it outperforms "
                      "AAV8 on human liver and underperforms it in mice. Choose the "
                      "preclinical model accordingly."),
    "AAVrh74": dict(tissue="skeletal muscle", backbone="aav", route="IV",
                    note="Clinically precedented for systemic skeletal-muscle delivery. "
                         "The default for the shield arm."),
    "AAV9": dict(tissue="skeletal muscle and heart", backbone="aav", route="IV",
                 note="Broad systemic distribution including heart, with substantial liver "
                      "uptake: pair it with hepatic detargeting."),
    "MyoAAV-1A": dict(tissue="skeletal muscle", backbone="aav", route="IV",
                      note="Engineered for muscle tropism through integrin binding, with a "
                           "large reported potency gain and much less liver uptake. Newer "
                           "than the alternatives and with less clinical history behind it."),
    "AAV1": dict(tissue="skeletal muscle", backbone="aav", route="intramuscular",
                 note="For local intramuscular delivery to a single muscle, as a dose-"
                      "finding or proof-of-expression step rather than a therapy."),
    "VSV-G": dict(tissue="T cells (ex vivo)", backbone="lenti", route="ex vivo transduction",
                  note="Standard pseudotype for ex-vivo T-cell engineering. Nothing is "
                       "administered to the patient but the finished cells, so capsid "
                       "serology and tissue tropism do not apply."),
    "BaEV-TR": dict(tissue="T and B cells (ex vivo)", backbone="lenti",
                    route="ex vivo transduction",
                    note="Baboon envelope pseudotype: transduces resting lymphocytes "
                         "without strong activation, which can preserve a less exhausted "
                         "phenotype in the product."),
}

# Promoters, grouped by the compartment they are for.  The grouping is what lets the
# designer notice a liver promoter on a muscle capsid.
PROMOTERS = {"ApoE-hAAT": 418, "hAAT": 380, "TBG": 460, "LP1": 802,
             "MHCK7": 770, "CK8": 447, "SPc5-12": 450, "tMCK": 720,
             "MND": 255, "EF1a": 1178, "EFS": 212,
             "CAG": 1733, "CMV": 508}
LIVER_PROMOTERS = {"ApoE-hAAT", "hAAT", "TBG", "LP1"}
MUSCLE_PROMOTERS = {"MHCK7", "CK8", "SPc5-12", "tMCK"}
UBIQUITOUS_PROMOTERS = {"CAG", "CMV", "EF1a", "EFS", "MND"}

POLYA = {"bGH": 225, "SV40": 122, "synthetic": 49, "none": 0}

# 3' UTR detargeting cassettes.  miR-142 sites suppress expression in haematopoietic
# cells, which is how a liver tolerance cassette avoids being presented by the very
# antigen-presenting cells whose instruction it is trying to rewrite; miR-122 sites
# suppress hepatic expression, which is what a muscle cassette wants.
DETARGET = {"miR-142x4": 88, "miR-142x2": 44, "miR-122x2": 44, "miR-122x4": 88}
IMMUNE_DETARGET = {"miR-142x2", "miR-142x4"}
LIVER_DETARGET = {"miR-122x2", "miR-122x4"}

# Lentiviral backbone elements.
LTR5_LEN = 634
PSI_LEN = 124
RRE_LEN = 234
CPPT_LEN = 118
LTR3_LEN = 234               # self-inactivating dU3
WPRE_LEN = 589
WPRE_SHORT_LEN = 247         # WPRE3

# Receptor domains for the deletion arm.
SIGNAL_PEPTIDES = {"CD8a": 63, "IgK": 60}
HINGES = {"CD8a hinge/TM": 204, "CD28 hinge/TM": 201}
COSTIM = {"4-1BB": 126, "CD28": 123, "none": 0}
CD3Z_LEN = 336
P2A_SEQ = "GGAAGCGGAGCTACTAACTTCAGCCTGCTGAAGCAGGCTGGAGACGTGGAGGAGAACCCTGGACCT"
MARKERS = {"none": 0, "tEGFR": 1071, "EGFP": 720}

# Fusion and secretion parts for the tolerance arm.
FC_LEN = 696                 # IgG1 CH2-CH3, as a secreted fusion partner
LINKER_LEN = 45              # (G4S)3 flexible linker

ITR_LEN = 145
KOZAK_SEQ = "GCCACC"
STOP_SEQ = "TAA"

def capsids_for_backbone(backbone: str):
    """The capsids or envelopes that can carry a given backbone.

    The arms do not share a backbone, so offering the whole catalogue in a prompt or a
    menu invites a choice the designer then has to reject.
    """
    return [k for k, v in CAPSIDS.items() if v["backbone"] == backbone]


# element kind -> (SVG colour, GenBank feature key)
KINDS = {
    "itr": ("#6b7f90", "repeat_region"), "ltr": ("#6b7f90", "LTR"),
    "pack": ("#9b7bd8", "misc_feature"), "promoter": ("#e8a317", "promoter"),
    "cds": ("#1fa971", "CDS"), "domain": ("#18a5b8", "misc_feature"),
    "marker": ("#e0483f", "CDS"), "reg": ("#7a63d1", "misc_feature"),
    "detarget": ("#17a2b8", "misc_feature"), "polya": ("#8497a5", "polyA_signal"),
    "stop": ("#c0392b", "misc_feature"), "link": ("#3b82d6", "misc_feature"),
}
# these elements take their sequence from the payload library or the patient input
BUILT_IN_IDS = {"goi", "kozak", "stop", "p2a"}
