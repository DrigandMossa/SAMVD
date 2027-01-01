"""A healthy-versus-affected VCF comparison for programs that work from a fixed gene list.

The program supplies `genes`, a dict from gene symbol to a short label saying what the gene is for there.
This module reads the VCF, compares the two samples of one patient and reports what differs in those genes.
It does not turn variants into designs: that step belongs to each program and is described in its notes.
"""

import os
import re
from typing import Dict, List, Optional, Tuple

from .compare import COMMON, GERMLINE, LOH, SOMATIC, TUMOR_ONLY, UNMATCHED, Comparison, Variant, compare, index_calls
from .vcf import open_text, read_vcf

_KINDS = {SOMATIC: "only in the affected sample", LOH: "inherited, heterozygosity lost in the affected sample",
          GERMLINE: "inherited", TUMOR_ONLY: "affected sample only, healthy sample not confident",
          UNMATCHED: "no healthy sample to compare", COMMON: "common in the population"}

# ClinVar significance values this module will translate. Anything else, such as "conflicting", is left out so
# that the variant stays unclassified in a program that treats unclassified as not safe.
_CLINVAR = {"benign": "benign", "likely_benign": "likely-benign", "benign/likely_benign": "likely-benign",
            "uncertain_significance": "vus", "likely_pathogenic": "likely-pathogenic",
            "pathogenic": "pathogenic", "pathogenic/likely_pathogenic": "likely-pathogenic"}
_SINGLE = re.compile(r"^[A-Z]\d+[A-Z]$")


def run_comparison(vcf: str, genes: Dict[str, str], normal_vcf: str = "", normal_sample: str = "",
                   affected_sample: str = "", include_filtered: bool = False, min_depth: int = 10) -> Comparison:
    """Read the file(s) and compare. Raises ValueError or OSError with a message fit to show."""
    if min_depth < 0:
        raise ValueError("--min-depth cannot be negative.")
    hdr, recs = read_vcf(open_text(vcf))
    other = None
    if normal_vcf:
        nh, nrecs = read_vcf(open_text(normal_vcf))
        other = index_calls(nrecs, nh, normal_sample, include_filtered=True)
    comp = compare(recs, hdr, normal_sample, affected_sample, {g: "gene" for g in genes}, None, None,
                   include_filtered, min_depth, True, other)
    if other is not None and affected_sample and affected_sample != comp.tumor:
        raise ValueError("Sample %r is not the sample in the affected-sample VCF (%s)." % (affected_sample, comp.tumor))
    return comp


def _line(v: Variant) -> str:
    bits = [v.label]
    if v.terms:
        bits.append(v.terms[0].replace("_", " "))
    bits.append(_KINDS.get(v.cls, v.cls))
    if v.t_vaf is not None:
        bits.append("allele fraction %.0f%%" % (100 * v.t_vaf))
    if v.clnsig:
        bits.append("ClinVar: %s" % v.clnsig.replace("_", " "))
    return "chr%s:%d  %s" % (v.chrom, v.pos, ", ".join(bits))


def gene_report(comp: Comparison, genes: Dict[str, str], closing: str = "") -> str:
    c = comp.counts
    lines = ["Variant comparison (VCF)"]
    if comp.mode == "paired":
        lines.append("  Healthy sample: %s | affected sample: %s%s" % (
            comp.normal, comp.tumor, " | reference %s" % comp.build if comp.build else ""))
        lines.append("  %s sites read. Only in the affected sample: %s. Inherited: %s (heterozygosity lost in the "
                     "affected sample at %s). Affected sample only, healthy sample not confident: %s." % (
                         format(comp.n_records, ","), format(c["somatic"], ","), format(c["germline"] + c["loh"], ","),
                         format(c["loh"], ","), format(c["tumor_only"], ",")))
    else:
        lines.append("  Sample: %s (no healthy sample)" % (comp.tumor or "unnamed"))
        lines.append("  %s sites read. Unmatched: %s. Common in the population: %s." % (
            format(comp.n_records, ","), format(c["unmatched"], ","), format(c["likely_germline"], ",")))
    for n in comp.notes:
        lines.append("  Note: " + n.replace("tumor", "affected-sample"))
    if comp.n_unannotated:
        lines.append("  %s variant(s) had no gene annotation, so they cannot be placed in a gene. Annotate the VCF "
                     "with SnpEff, VEP or ANNOVAR." % format(comp.n_unannotated, ","))
    by: Dict[str, List[Variant]] = {}
    for v in comp.variants:
        if v.gene in genes:
            by.setdefault(v.gene, []).append(v)
    lines.append("\nGenes this program uses")
    for gene, what in genes.items():
        vs = by.get(gene)
        if vs:
            lines.append("  %s (%s): %d variant(s)" % (gene, what, len(vs)))
            lines.extend("      " + _line(v) for v in vs[:6])
        else:
            lines.append("  %s (%s): no variant found" % (gene, what))
    others = [v for v in comp.of(SOMATIC) if v.gene not in genes and v.terms]
    if others:
        lines.append("\nOther protein-changing variants only in the affected sample: %d (first 10 shown)" % len(others))
        lines.extend("  %s  %s" % (v.gene or "?", _line(v)) for v in others[:10])
    lines.append("\nLimits: results depend on the variant caller and its filters. Low depth, mosaicism and "
                 "copy-number changes all hide or distort allele fractions, and a gene with no variant may only "
                 "mean it was not covered. Confirm every call before relying on it.")
    if closing:
        lines.append(closing)
    return "\n".join(lines)


def classification_rows(comp: Comparison, genes: Dict[str, str]) -> List[Tuple[str, str, str]]:
    """(label, classification, gene) for variants in `genes` whose ClinVar significance the file carries."""
    rows, seen = [], set()
    for v in comp.variants:
        if v.gene not in genes or not v.protein or not _SINGLE.match(v.protein):
            continue
        cls = _CLINVAR.get((v.clnsig or "").lower())
        if cls and (v.gene, v.protein) not in seen:
            seen.add((v.gene, v.protein))
            rows.append((v.protein, cls, v.gene))
    return rows


def variants_tsv(comp: Comparison) -> str:
    cols = ["chrom", "pos", "ref", "alt", "class", "gene", "effect", "impact", "protein", "cdna", "healthy_gt",
            "affected_gt", "healthy_vaf", "affected_vaf", "healthy_dp", "affected_dp", "filter", "clinvar"]
    rows = ["\t".join(cols)]

    def f(x):
        return "" if x is None else ("%.3f" % x if isinstance(x, float) else str(x))
    for v in comp.variants:
        rows.append("\t".join(f(x) for x in (v.chrom, v.pos, v.ref, v.alt, v.cls, v.gene, ",".join(v.terms or ()),
                                             v.impact, v.protein, v.cdna, v.n_gt, v.t_gt, v.n_vaf, v.t_vaf, v.n_dp,
                                             v.t_dp, v.filter, v.clnsig)))
    return "\n".join(rows) + "\n"


def write_gene_files(comp: Comparison, genes: Dict[str, str], outdir: str, stem: str, closing: str = "",
                     classify: bool = False) -> List[str]:
    """Write the report and the variant table, and (classify=True) a --classify template from ClinVar values."""
    os.makedirs(outdir, exist_ok=True)
    safe = "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in stem)[:100] or "sample"
    items = [("%s_variants.txt" % safe, gene_report(comp, genes, closing) + "\n"),
             ("%s_variants.tsv" % safe, variants_tsv(comp))]
    rows = classification_rows(comp, genes) if classify else []
    if rows:
        head = ("# Classifications taken from the ClinVar significance in the VCF. Nothing here was judged by this\n"
                "# tool. Positions are those of the annotator's transcript: check that they match the payload\n"
                "# isoform before passing this file to --classify. Variants with no ClinVar value are not listed\n"
                "# and stay unclassified.\n")
        items.append(("%s_classify.tsv" % safe, head + "".join("%s\t%s\t# %s\n" % r for r in rows)))
    paths = []
    for name, text in items:
        p = os.path.join(outdir, name)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        paths.append(p)
    return paths
