import contextlib
import gzip
import io
import os
import tempfile
import unittest

from samvd.cli.run import main
from samvd.variants import (classification_rows, gene_report, index_calls, looks_like_vcf, open_text, read_vcf,
                            run_comparison, write_gene_files)
from samvd.variants.compare import compare
from samvd.variants.program import genes as program_genes

G1, G2 = "HMGCR", "CD59"          # two genes this program uses
ANN_HEAD = '##INFO=<ID=ANN,Number=.,Type=String,Description="Annotations">\n##INFO=<ID=CLNSIG,Number=.,Type=String,Description="x">\n'
COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def ann(gene, term, impact, hgvs_c, hgvs_p, extra=""):
    return "%sANN=T|%s|%s|%s|g|transcript|t|protein_coding|1/2|%s|%s" % (extra, term, impact, gene, hgvs_c, hgvs_p)


def vcf(rows, samples=("H", "A")):
    return "##fileformat=VCFv4.2\n##reference=GRCh38\n" + ANN_HEAD + COLS + "\t".join(samples) + "\n" + \
           "".join(r + "\n" for r in rows)


def row(chrom, pos, n, a, info, ref="C", alt="T", flt="PASS"):
    return "\t".join([chrom, str(pos), ".", ref, alt, "50", flt, info, "GT:AD:DP", n, a])


HET, HOM, REF = "0/1:15,14:29", "1/1:0,40:40", "0/0:30,0:30"
TEXT = vcf([
    row("1", 100, REF, "0/1:20,9:29", ann(G1, "missense_variant", "MODERATE", "c.1A>G", "p.Ala53Thr")),
    row("2", 200, HET, HET, ann(G2, "missense_variant", "MODERATE", "c.2A>G", "p.Gly167Asp", "CLNSIG=Benign;")),
    row("3", 300, HET, HET, ann(G2, "missense_variant", "MODERATE", "c.3A>G", "p.Pro100Ser", "CLNSIG=Uncertain_significance;")),
    row("4", 400, HET, HET, ann(G2, "missense_variant", "MODERATE", "c.4A>G", "p.Lys9Arg", "CLNSIG=Conflicting_classifications_of_pathogenicity;")),
    row("5", 500, REF, "0/1:20,9:29", ann("NOTMINE", "missense_variant", "MODERATE", "c.1A>G", "p.Met1Val")),
    row("6", 600, HET, HOM, ann(G1, "stop_gained", "HIGH", "c.6C>T", "p.Gln4Ter"))])


def write(d, text, name="p.vcf"):
    p = os.path.join(d, name)
    with open(p, "w") as fh:
        fh.write(text)
    return p


class Reader(unittest.TestCase):
    def test_reads_samples_and_annotation(self):
        h, it = read_vcf(TEXT.splitlines(True))
        self.assertEqual(h.samples, ["H", "A"])
        self.assertEqual(h.build_hint, "GRCh38")
        self.assertEqual(next(it).pos, 100)

    def test_gzip_is_detected_by_content(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "noext")
            with gzip.open(p, "wt") as fh:
                fh.write(TEXT)
            with open_text(p) as fh:
                self.assertTrue(looks_like_vcf(fh.read()))

    def test_no_header_is_an_error(self):
        with self.assertRaises(ValueError):
            read_vcf(["##fileformat=VCFv4.2\n", "1\t1\n"])


class Comparison(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.f = write(self.d, TEXT)
        self.genes = {G1: "one", G2: "two"}

    def comp(self, **kw):
        return run_comparison(self.f, self.genes, normal_sample="H", affected_sample="A", **kw)

    def test_classes_and_genes(self):
        c = self.comp()
        self.assertEqual((c.counts["somatic"], c.counts["germline"], c.counts["loh"]), (2, 3, 1))
        self.assertEqual({v.gene for v in c.variants if v.gene in self.genes}, {G1, G2})

    def test_report_names_genes_with_and_without_variants(self):
        txt = gene_report(self.comp(), {G1: "one", G2: "two", "ABSENT": "three"})
        self.assertIn("%s (one): 2 variant(s)" % G1, txt)
        self.assertIn("ABSENT (three): no variant found", txt)
        self.assertIn("NOTMINE", txt)                      # protein-changing, only in the affected sample
        self.assertIn("heterozygosity lost", txt)

    def test_clinvar_rows_keep_only_values_that_translate(self):
        rows = classification_rows(self.comp(), self.genes)
        self.assertEqual(sorted((a, b) for a, b, _ in rows), [("G167D", "benign"), ("P100S", "vus")])

    def test_files(self):
        out = os.path.join(self.d, "o")
        paths = write_gene_files(self.comp(), self.genes, out, "A", "closing words", classify=True)
        names = sorted(os.path.basename(p) for p in paths)
        self.assertEqual(names, ['A_classify.tsv', 'A_variants.tsv', 'A_variants.txt'])
        with open(paths[0]) as fh:
            self.assertIn("closing words", fh.read())

    def test_filtered_sites_are_skipped_unless_asked(self):
        p = write(self.d, vcf([row("1", 100, REF, HET, ann(G1, "missense_variant", "MODERATE", "c.1A>G",
                                                           "p.Ala53Thr"), flt="LowQual")]), "f.vcf")
        self.assertEqual(run_comparison(p, self.genes, "", "H", "A").counts["somatic"], 0)
        self.assertEqual(run_comparison(p, self.genes, "", "H", "A", include_filtered=True).counts["somatic"], 1)

    def test_low_depth_healthy_sample_claims_nothing(self):
        p = write(self.d, vcf([row("1", 100, "0/0:2,0:2", HET, ann(G1, "missense_variant", "MODERATE", "c.1A>G",
                                                                 "p.Ala53Thr"))]), "l.vcf")
        c = run_comparison(p, self.genes, "", "H", "A")
        self.assertEqual((c.counts["somatic"], c.counts["tumor_only"]), (0, 1))

    def test_single_sample_is_not_called_acquired(self):
        p = write(self.d, vcf(["1\t100\t.\tC\tT\t50\tPASS\t" + ann(G1, "missense_variant", "MODERATE", "c.1A>G",
                                                              "p.Ala53Thr") + "\tGT:AD:DP\t0/1:20,9:29"],
                              samples=("A",)), "s.vcf")
        c = run_comparison(p, self.genes)
        self.assertEqual((c.mode, c.counts["unmatched"], c.counts["somatic"]), ("tumor_only", 1, 0))
        self.assertIn("no healthy sample", gene_report(c, self.genes).lower())

    def test_separate_healthy_file(self):
        hp = write(self.d, vcf(["2\t200\t.\tC\tT\t50\tPASS\t.\tGT:AD:DP\t" + HET], samples=("HEALTHY",))
                   .replace("GT:AD:DP\t", "GT:AD:DP\t", 1), "h.vcf")
        ap = write(self.d, vcf([row("2", 200, "x", HOM, ann(G2, "missense_variant", "MODERATE", "c.2A>G",
                                                           "p.Gly167Asp"))], samples=("AFF",)).replace("\tx\t", "\t", 1),
                   "a.vcf")
        c = run_comparison(ap, self.genes, normal_vcf=hp)
        self.assertEqual(c.counts["loh"], 1)

    def test_sample_errors(self):
        with self.assertRaises(ValueError):
            run_comparison(self.f, self.genes)                                       # two samples, none named
        with self.assertRaises(ValueError):
            run_comparison(self.f, self.genes, "", "H", "H")
        with self.assertRaises(ValueError):
            run_comparison(self.f, self.genes, "", "H", "nope")
        with self.assertRaises(ValueError):
            run_comparison(self.f, self.genes, "", "H", "A", min_depth=-1)


class Program(unittest.TestCase):
    def test_gene_table(self):
        g = program_genes()
        self.assertIn(G1, g)
        self.assertIn(G2, g)
        self.assertTrue(all(isinstance(v, str) and v for v in g.values()))


class Cli(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.f = write(self.d, TEXT)

    def run_cli(self, args):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = main(args)
        return code, out.getvalue(), err.getvalue()

    def test_vcf_report_and_files(self):
        code, out, err = self.run_cli(["--vcf", self.f, "--normal-sample", "H", "--affected-sample", "A",
                                       "--out", self.d])
        self.assertEqual(code, 0, err)
        self.assertIn("Variant comparison (VCF)", out)
        self.assertTrue(os.path.exists(os.path.join(self.d, "A_variants.tsv")))

    def test_tumour_spelling_is_an_alias(self):
        code, _o, err = self.run_cli(["--vcf", self.f, "--normal-sample", "H", "--tumour-sample", "A", "--out", self.d])
        self.assertEqual(code, 0, err)

    def test_errors_exit_2(self):
        self.assertEqual(self.run_cli(["--normal-vcf", self.f])[0], 2)
        self.assertEqual(self.run_cli(["--vcf", os.path.join(self.d, "missing.vcf")])[0], 2)
        self.assertEqual(self.run_cli(["--vcf", self.f])[0], 2)                      # two samples, none named
        bad = write(self.d, "not a vcf\n", "x.txt")
        self.assertEqual(self.run_cli(["--vcf", bad])[0], 2)


class ClassifyFile(unittest.TestCase):
    def test_template_is_read_by_the_program_and_nothing_unclassified_leaks_in(self):
        from samvd.patient.parse import read_classifications
        d = tempfile.mkdtemp()
        f = write(d, TEXT)
        comp = run_comparison(f, {G1: "one", G2: "two"}, "", "H", "A")
        paths = write_gene_files(comp, {G1: "one", G2: "two"}, d, "A", classify=True)
        got = read_classifications([p for p in paths if p.endswith("_classify.tsv")][0])
        self.assertEqual(got, {"G167D": "benign", "P100S": "vus"})


if __name__ == "__main__":
    unittest.main()
