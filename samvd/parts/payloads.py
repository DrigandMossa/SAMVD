"""Payload library.

Each entry carries the reference CDS length (bp, including the stop codon), the protein
length, the RefSeq to fetch as --reference, and the fields the eligibility gate reads.

Two fields do most of the work:

  allele_rule  Which allele belongs in this payload, and why.
               "identity" - the payload is an ANTIGEN. Its job is to be recognised, so the
                   patient's own sequence is the right molecule: a tolerogen built from the
                   reference misses any private epitope the patient's own T cells see, and
                   a receptor built from the reference displays a surface the patient's own
                   autoantibody may bind less well. Function is irrelevant because these
                   payloads are deliberately dead.
               "function" - the payload is a PROTEIN THAT HAS TO WORK. The patient's own
                   allele is delivered only when it is cleared, exactly as in an
                   augmentation design: an unproven variant in a complement regulator buys
                   nothing and can cost the fibre its protection.
               "none" - nothing of the patient's goes in.
               The two rules point in opposite directions on purpose. Collapsing them into
               one default is the mistake this field exists to prevent.

  inactivate   Whether the designer destroys the active site in the emitted sequence. True
               only where the construct is expressed in the cytosol of a cell that could
               use it: a tolerogen in hepatocytes. False for the chimeric receptor, whose
               displayed domain keeps its native sequence on purpose - it is extracellular,
               with no substrate or NADPH to work on, and it has to present the surface the
               patient's autoantibody actually binds. Four substituted residues in a
               receptor's displayed domain is four chances to lose the epitope for no gain.

  catalytic    Whether the payload retains HMGCR enzymatic activity. A tolerogen with a
               live active site is a cholesterol-synthesis gene delivered to the liver of a
               patient who was taking a statin, and the gate refuses it.

REGION AND EPITOPE BOUNDARIES ARE APPROXIMATE.  They route a variant to the right rule;
they are not a substitute for the RefSeq record or for this patient's own epitope mapping.
Where a length is marked unverified, paste the real CDS and samvd uses its length instead.
"""

from typing import Dict

from .immunology import CONCATEMER_RESTRICTION

# HMGCR, the autoantigen.  888 residues: an N-terminal sterol-sensing membrane region, a
# linker, and the C-terminal catalytic domain that carries the autoantibody epitopes.
TARGET = dict(
    gene="HMGCR", cds=2667, aa=888, locus="5q13.3",
    refseq="NM_000859.3 / NP_000850.1",
    catalytic=(460, 888), membrane=(1, 339),
    active_site=(559, 691, 767, 866),
    note="3-hydroxy-3-methylglutaryl-CoA reductase, the rate-limiting enzyme of cholesterol "
         "synthesis and the statin target. The membrane region (about 1-339) anchors it in "
         "the ER and senses sterols; the catalytic domain (about 460-888) is cytosolic, "
         "folds on its own, and is where anti-HMGCR autoantibodies bind. Boundaries are "
         "approximate; confirm against the RefSeq record.")

PAYLOADS: Dict[str, dict] = {
    # ---------------- tolerance arm: rewrite the CD4 instruction ----------------
    "HMGCR-CD-dead": dict(
        gene="HMGCR", arm="tolerance", cds=1290, aa=429, synthetic=False,
        allele_rule="identity", catalytic=False, inactivate=True, antigen="HMGCR",
        vector="aav", refseq=TARGET["refseq"], locus="5q13.3",
        regions=[(1, 339, "membrane-sterol-sensing"), (340, 459, "linker"),
                 (460, 888, "catalytic-autoepitope")],
        epitope=(460, 888), epitope_name="catalytic domain",
        restriction=[], watch={},
        note="The catalytic domain with the active site destroyed, expressed in hepatocytes "
             "to present the whole autoepitope region to the liver's tolerogenic "
             "machinery. Lead payload of the tolerance arm. Carries every class II peptide "
             "the domain can yield, so it does not depend on the patient's HLA type, and it "
             "cannot add flux to the mevalonate pathway. Substituting an active-site "
             "residue can perturb local folding, so confirm that the patient's "
             "autoantibody still binds the dead protein before committing: an epitope you "
             "destroyed is an epitope you cannot tolerise to.",
        verified_length=False),
    "HMGCR-CD-Fc": dict(
        gene="HMGCR", arm="tolerance", cds=1983, aa=660, synthetic=False,
        allele_rule="identity", catalytic=False, inactivate=True, antigen="HMGCR",
        vector="aav", refseq=TARGET["refseq"], locus="5q13.3",
        regions=[(1, 339, "membrane-sterol-sensing"), (340, 459, "linker"),
                 (460, 888, "catalytic-autoepitope")],
        epitope=(460, 888), epitope_name="catalytic domain",
        restriction=[], watch={},
        note="The same dead catalytic domain secreted as an IgG1 Fc fusion, which extends "
             "its half-life and routes it through Fc receptors on tolerogenic antigen-"
             "presenting cells. Costs about 700 bp over the bare domain and puts the "
             "antigen into circulation, where existing anti-HMGCR IgG will bind it: in a "
             "patient with a high titre expect immune complexes, and clear that risk before "
             "choosing it over the non-secreted payload.",
        verified_length=False),
    "HMGCR-epitope-string": dict(
        gene="HMGCR", arm="tolerance", cds=405, aa=134, synthetic=True,
        allele_rule="identity", catalytic=False, inactivate=False, antigen="HMGCR",
        vector="aav", refseq="n/a - supply the construct with --override goi=FILE",
        locus="n/a",
        regions=[(1, 339, "membrane-sterol-sensing"), (340, 459, "linker"),
                 (460, 888, "catalytic-autoepitope")],
        epitope=(460, 888), epitope_name="selected catalytic-domain peptides",
        restriction=list(CONCATEMER_RESTRICTION), watch={},
        note="A concatemer of class II peptides from the catalytic domain, small enough to "
             "leave the whole packaging budget for regulatory elements. It is also a bet on "
             "restriction: the peptides were selected for presentation by particular DRB1 "
             "alleles, so in a patient carrying neither of them the construct may never "
             "reach a T cell. Use it when the HLA type matches and the budget is tight; use "
             "the whole dead domain otherwise. Length is approximate: paste your construct.",
        verified_length=False),
    "HMGCR-CD-active": dict(
        gene="HMGCR", arm="tolerance", cds=1290, aa=429, synthetic=False,
        allele_rule="identity", catalytic=True, inactivate=False, antigen="HMGCR",
        vector="aav", refseq=TARGET["refseq"], locus="5q13.3",
        regions=[(1, 339, "membrane-sterol-sensing"), (340, 459, "linker"),
                 (460, 888, "catalytic-autoepitope")],
        epitope=(460, 888), epitope_name="catalytic domain",
        restriction=[], watch={},
        note="The unmodified catalytic domain. Listed so the comparison is explicit, and "
             "refused by the designer: the isolated domain is enzymatically active, so this "
             "is a constitutive cholesterol-synthesis gene delivered to the liver of a "
             "patient who was taking a statin to suppress exactly that pathway. Use "
             "HMGCR-CD-dead.",
        verified_length=False),

    # ---------------- deletion arm: delete the B-cell instruction ----------------
    "HMGCR-CAAR": dict(
        gene="HMGCR", arm="deletion", cds=2016, aa=671, synthetic=False,
        allele_rule="identity", catalytic=False, inactivate=False, antigen="HMGCR",
        vector="lenti", refseq=TARGET["refseq"], locus="5q13.3",
        regions=[(1, 339, "membrane-sterol-sensing"), (340, 459, "linker"),
                 (460, 888, "catalytic-autoepitope")],
        epitope=(460, 888), epitope_name="displayed catalytic domain",
        restriction=[], watch={},
        note="A chimeric autoantibody receptor: the autoantigen itself replaces the usual "
             "binding domain, so the T cell kills only the B cells whose surface "
             "immunoglobulin recognises HMGCR and leaves the rest of the repertoire alone. "
             "The displayed domain is normally cytosolic, so forcing it through the "
             "secretory pathway risks misfolding and adds N-glycosylation the native "
             "antigen never carries; confirm that the patient's own autoantibody binds the "
             "surface-expressed receptor before manufacturing. Deletes the cells that are "
             "making the antibody, but not the antibody already in circulation.",
        verified_length=False),
    "HMGCR-CAAR-28z": dict(
        gene="HMGCR", arm="deletion", cds=2013, aa=670, synthetic=False,
        allele_rule="identity", catalytic=False, inactivate=False, antigen="HMGCR",
        vector="lenti", refseq=TARGET["refseq"], locus="5q13.3",
        regions=[(1, 339, "membrane-sterol-sensing"), (340, 459, "linker"),
                 (460, 888, "catalytic-autoepitope")],
        epitope=(460, 888), epitope_name="displayed catalytic domain",
        restriction=[], watch={},
        note="The same receptor with CD28 rather than 4-1BB costimulation: faster, more "
             "cytotoxic, shorter-lived. For deleting a defined autoreactive clone, "
             "persistence is the property that matters, so 4-1BB is the default and this is "
             "the alternative to reach for if the first product underperforms.",
        verified_length=False),

    # ---------------- shield arm: block the effector step ----------------
    "CD59": dict(
        gene="CD59", arm="shield", cds=387, aa=128, synthetic=False,
        allele_rule="function", catalytic=False, inactivate=False, antigen="",
        vector="aav", refseq="NM_000611 / UniProt P13987", locus="11p13",
        regions=[(1, 128, "other")], epitope=None, restriction=[], watch={},
        note="Blocks assembly of the membrane attack complex at the last step, by stopping "
             "C9 from joining C5b-8. The smallest payload in the catalogue and the most "
             "direct answer to sarcolemmal C5b-9. Native CD59 is GPI-anchored, and GPI "
             "anchors are shed and redistributed, so a transmembrane-anchored version holds "
             "its position on the fibre better; supply that construct rather than the native "
             "CDS if that is the design.",
        verified_length=True),
    "CD55": dict(
        gene="CD55", arm="shield", cds=1146, aa=381, synthetic=False,
        allele_rule="function", catalytic=False, inactivate=False, antigen="",
        vector="aav", refseq="NM_000574 / UniProt P08173", locus="1q32.2",
        regions=[(1, 381, "other")], epitope=None, restriction=[], watch={},
        note="Decay-accelerating factor, which breaks up the C3 and C5 convertases and so "
             "acts upstream of CD59. Intervening earlier also suppresses C3a and C5a, which "
             "recruit the macrophages that dominate the infiltrate in this myopathy.",
        verified_length=True),
    "CD55-CD59": dict(
        gene="CD55 + CD59 fusion", arm="shield", cds=1500, aa=499, synthetic=True,
        allele_rule="none", catalytic=False, inactivate=False, antigen="",
        vector="aav", refseq="n/a - supply the construct with --override goi=FILE",
        locus="n/a", regions=[], epitope=None, restriction=[], watch={},
        note="Both regulators in one open reading frame, braking the cascade at the "
             "convertase and again at membrane-attack-complex assembly. Still small enough "
             "for one AAV with headroom. A fusion is a new protein, not two known ones: it "
             "needs its own activity assay for both halves and its own immunogenicity "
             "assessment. Length is approximate: paste your construct.",
        verified_length=False),
}


def region_map(key: str, catalytic_start: int = 0):
    """Region map for a payload, with an optional override of the catalytic-domain start.

    An out-of-range value is rejected rather than applied.  Accepting one would renumber
    the map so that every variant fell outside the autoepitope region, and the epitope
    coverage check would then report a clean result for a patient it had stopped looking
    at - the same class of failure as a mistyped flag silently clearing a gate.
    """
    p = PAYLOADS[key]
    regions = list(p["regions"])
    if not catalytic_start:
        return regions
    if not regions:
        return regions
    aa = TARGET["aa"]
    if catalytic_start < 2 or catalytic_start > aa:
        raise ValueError(
            "--catalytic-start %d is out of range: give a residue between 2 and %d. A value "
            "outside the protein renumbers the region map so that no variant falls in the "
            "autoepitope region, which would report clean epitope coverage for a patient "
            "whose coverage was never checked." % (catalytic_start, aa))
    return [(1, 339, "membrane-sterol-sensing"), (340, catalytic_start - 1, "linker"),
            (catalytic_start, aa, "catalytic-autoepitope")]


def region_of(key: str, pos: int, catalytic_start: int = 0) -> str:
    for lo, hi, name in region_map(key, catalytic_start):
        if lo <= pos <= hi:
            return name
    return "other"


def epitope_window(key: str, catalytic_start: int = 0):
    """The window this payload must cover, moved with the region map if it was overridden."""
    p = PAYLOADS[key]
    window = p.get("epitope")
    if not window or not catalytic_start:
        return window
    if window == (TARGET["catalytic"][0], TARGET["aa"]):
        return (catalytic_start, TARGET["aa"])
    return window
