"""Run with python -m unittest discover -s test -v."""
import gzip
import io
import subprocess
import sys
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path

import numpy as np
import pysam
import bsgenova as caller

ROOT = Path(__file__).resolve().parents[1]


def row(ref="A", counts=(0, 0, 20, 0, 0, 0, 20, 0), pos=1):
    return "\t".join(map(str, ["chr1", ref, pos, "CG", "CG",
                               *counts[:4], 0, *counts[4:], 0, "nan"]))


def params(**kwargs):
    values = dict(infile="-", outprefix="unused", sampleID="s",
                  mutation_rate=.001, error_rate=.03, methy_cg=.6,
                  methy_ncg=.01, min_depth=10, pvalue=.01, shrink_depth=60,
                  batch_size=2, num_process=1, pool_lower_num=1, pool_upper_num=1)
    values.update(kwargs)
    result = caller.SNVparams(Namespace(**values))
    result.set_model_params()
    return result


class RegressionTests(unittest.TestCase):
    def test_batch_boundaries_and_blank_lines(self):
        for size in (1, 2, 3, 7, 8):
            reader = caller.LineFile.__new__(caller.LineFile)
            reader.input = io.StringIO("1\n2\n\n3\n4\n5\n6\n7\n")
            reader.batchSize = size
            reader.exhausted = False
            actual = []
            while True:
                batch = next(reader)
                if batch is None:
                    break
                actual.extend(batch)
            self.assertEqual(actual, list("1234567"))

    def test_truncated_gzip_raises(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "broken.gz"
            path.write_bytes(gzip.compress((row() + "\n").encode())[:-8])
            reader = caller.LineFile(str(path), 10)
            try:
                with self.assertRaises(EOFError):
                    next(reader)
            finally:
                reader.close()

    def test_raw_depth_and_minimum_depth(self):
        result = caller.BS_SNV_Caller_batch(
            [row(counts=(0, 0, 1000, 0, 0, 0, 1000, 0))],
            params(min_depth=1000))
        self.assertIsNotNone(result)
        self.assertEqual(result.snv[0].split()[-2:], ["1000", "1000"])
        self.assertIn("DP=2000;DPW=1000;DPC=1000", result.vcf[0])

    def test_map_genotype_and_quality(self):
        # Previously called GT despite TT having the largest posterior;
        # GQH was 773 even though homozygosity was uncertain.
        counts = np.array([1, 0, 0, 0, 6, 41, 0, 3])
        p = params()
        result = caller.BS_SNV_Caller_batch([row("C", counts)], p)
        fields = result.vcf[0].strip().split("\t")
        alleles = [fields[3]] + fields[4].split(",")
        sample = fields[9].split(":")
        self.assertEqual([alleles[int(i)] for i in sample[0].split("/")], ["T", "T"])
        loglik = counts[[0, 1, 2, 3, 5, 4, 7, 6]] @ p.loglik["CG"]
        posterior = np.exp(loglik - loglik.max()) * p.priors["C"]
        posterior /= posterior.sum()
        self.assertEqual(int(sample[1]), int(caller.phredScore(np.delete(posterior, 1).sum())))
        self.assertEqual(int(sample[2]), int(caller.phredScore(posterior[4:].sum())))
        self.assertLess(int(sample[2]), 5)

    def run_caller(self, tmp, mode, content, extra=(), stdin=False):
        source = Path(tmp) / "input.txt"
        source.write_text(content)
        prefix = Path(tmp) / mode
        process, ordered = {"single": (1, "True"), "ordered": (2, "True"),
                            "unordered": (2, "False")}[mode]
        run = subprocess.run(
            [sys.executable, str(ROOT / "bsgenova.py"), "-i", "-" if stdin else str(source),
             "-o", str(prefix), "-P", str(process),
             *(["--keep-order", ordered] if mode != "single" else []),
             "--batch-size", "2", "--pool-upper-num", "1", *extra],
            input=content if stdin else None, capture_output=True, text=True, timeout=30)
        return run, prefix

    def test_modes_keep_all_variants_and_skip_empty_batches(self):
        content = "\n".join([
            row(counts=(20, 0, 0, 0, 20, 0, 0, 0), pos=1),
            row(counts=(20, 0, 0, 0, 20, 0, 0, 0), pos=2),
            *[row(pos=i) for i in range(3, 10)]]) + "\n"
        with tempfile.TemporaryDirectory() as tmp:
            results = []
            for mode in ("single", "ordered", "unordered"):
                run, prefix = self.run_caller(tmp, mode, content)
                self.assertEqual(run.returncode, 0, run.stderr)
                with gzip.open(str(prefix) + ".vcf.gz", "rt") as handle:
                    records = [line.strip() for line in handle if not line.startswith("#")]
                positions = [int(line.split("\t")[1]) for line in records]
                self.assertEqual(sorted(positions), list(range(3, 10)))
                if mode != "unordered":
                    self.assertEqual(positions, sorted(positions))
                results.append(sorted(records))
            self.assertEqual(results[0], results[1])
            self.assertEqual(results[0], results[2])

    def test_worker_errors_propagate_in_all_modes(self):
        content = "\n".join(row(counts=("bad", 0, 0, 0, 0, 0, 0, 0), pos=i)
                            for i in range(20)) + "\n"
        with tempfile.TemporaryDirectory() as tmp:
            for mode in ("single", "ordered", "unordered"):
                run, _ = self.run_caller(tmp, mode, content)
                self.assertNotEqual(run.returncode, 0)
                self.assertIn("ValueError", run.stderr)

    def test_vcf_allele_ties_and_reference_only_format(self):
        cases = [
            ([0, .5, .5, 0, 0, 0, 0, 0, 0, 0], "T,C", "1/1", "0.500,0.500"),
            ([0, 0, 0, 0, 0, 0, 0, 1, 0, 0], "C,G", "1/2", "0.500,0.500"),
            ([0, .4, .4, .2, 0, 0, 0, 0, 0, 0], "T,C,G", "1/1", "0.400,0.400,0.200"),
            ([1, 0, 0, 0, 0, 0, 0, 0, 0, 0], ".", "0/0", None),
        ]
        for posterior, alt, gt, af in cases:
            with self.subTest(alt=alt):
                p = params()
                p.pvalue = 1.1
                p.loglik = {context: np.zeros((8, 10)) for context in ("CG", "CH")}
                p.priors["A"] = np.array(posterior)
                fields = caller.BS_SNV_Caller_batch([row()], p).vcf[0].strip().split("\t")
                self.assertEqual(fields[4], alt)
                self.assertEqual(fields[9].split(":")[0], gt)
                if af is None:
                    self.assertNotIn("AF=", fields[7])
                else:
                    self.assertEqual(fields[7].split("AF=")[1], af)

    def test_parallel_validation_and_nonvariant_contigs(self):
        reference_only = row(counts=(20, 0, 0, 0, 20, 0, 0, 0)).replace("chr1", "chr2")
        with tempfile.TemporaryDirectory() as tmp:
            content = row() + "\n" + row(pos=2) + "\n" + reference_only + "\n"
            run, prefix = self.run_caller(tmp, "ordered", content)
            self.assertEqual(run.returncode, 0, run.stderr)
            with pysam.VariantFile(str(prefix) + ".vcf.gz") as handle:
                self.assertEqual(list(handle.header.contigs), ["chr1", "chr2"])
                self.assertEqual([r.contig for r in handle], ["chr1", "chr1"])
            for count in ("bad", "-1", "1.5", "", "9223372036854775808"):
                with self.subTest(count=count):
                    bad = row(counts=(count, 0, 20, 0, 0, 0, 20, 0), pos=3)
                    run, _ = self.run_caller(tmp, "ordered", row() + "\n" + row(pos=2) + "\n" + bad + "\n")
                    self.assertNotEqual(run.returncode, 0)
                    self.assertRegex(run.stderr, "ValueError|OverflowError")

    def test_unused_columns_remain_ignored(self):
        fields = row().split("\t")
        fields[4] = fields[9] = fields[14] = fields[15] = "unused"
        self.assertEqual(caller.BS_SNV_Caller_batch(["\t".join(fields)], params()),
                         caller.BS_SNV_Caller_batch([row()], params()))

    def test_prepared_batch_matches_text_batch(self):
        lines = [row("C", (1, 0, 0, 0, 6, 41, 0, 3)),
                 row(pos=2), row("N", pos=3),
                 row(counts=(0, 0, 1000, 0, 0, 0, 1000, 0), pos=4)]
        contigs = set()
        batch = caller.prepare_batch(lines, 1, contigs, None)
        self.assertEqual(contigs, {"chr1"})
        self.assertEqual(batch.reads.tolist()[0], [1, 0, 0, 0, 41, 6, 3, 0])
        expected = caller.BS_SNV_Caller_batch(lines, params())
        actual = caller.BS_SNV_Caller_batch(batch, params())
        self.assertEqual(actual, expected)
        self.assertEqual([line.split("\t")[1] for line in actual.vcf], ["1", "2", "4"])

    def test_empty_and_filtered_batches(self):
        self.assertIsNone(caller.BS_SNV_Caller_batch([], params()))
        for lines in ([row("N")], [row(counts=(1, 0, 0, 0, 0, 0, 0, 0))]):
            self.assertIsNone(caller.BS_SNV_Caller_batch(lines, params()))

    def test_bgzf_global_sort_headers_and_index(self):
        content = "\n".join(row(pos=pos).replace("chr1", chrom)
                            for chrom, pos in [("chr2", 9), ("chr1", 8),
                                               ("chr2", 1), ("chr1", 2), ("chr1", 2)]) + "\n"
        with tempfile.TemporaryDirectory() as tmp:
            for mode in ("single", "ordered", "unordered"):
                run, prefix = self.run_caller(tmp, mode, content, stdin=True)
                self.assertEqual(run.returncode, 0, run.stderr)
                if mode != "single":
                    self.assertIn("deprecated", run.stderr)
                path = str(prefix) + ".vcf.gz"
                with pysam.VariantFile(path) as handle:
                    self.assertEqual(list(handle.header.contigs), ["chr1", "chr2"])
                    actual = [(record.contig, record.pos) for record in handle]
                self.assertEqual(actual, [("chr1", 2), ("chr1", 2), ("chr1", 8),
                                          ("chr2", 1), ("chr2", 9)])
                with gzip.open(str(prefix) + ".snv.gz", "rt") as handle:
                    self.assertEqual([(f[0], int(f[1])) for f in
                                      (line.split("\t") for line in handle)], actual)
                pysam.tabix_index(path, preset="vcf", force=True)
                with pysam.VariantFile(path) as handle:
                    self.assertEqual([r.pos for r in handle.fetch("chr2", 0, 10)], [1, 9])

    def test_reference_order_lengths_and_coordinate_conversion(self):
        content = row(pos=0) + "\n" + row(pos=9).replace("chr1", "chr2") + "\n"
        with tempfile.TemporaryDirectory() as tmp:
            fai = Path(tmp) / "reference.fa.fai"
            fai.write_text("chr2\t10\t0\t0\t0\nchr1\t20\t0\t0\t0\n")
            run, prefix = self.run_caller(tmp, "ordered", content,
                                          ["--input-coordinate-base", "0", "--reference-fai", str(fai)])
            self.assertEqual(run.returncode, 0, run.stderr)
            with pysam.VariantFile(str(prefix) + ".vcf.gz") as handle:
                self.assertEqual(list(handle.header.contigs), ["chr2", "chr1"])
                self.assertEqual(handle.header.contigs["chr1"].length, 20)
                self.assertEqual([(r.contig, r.pos) for r in handle], [("chr2", 10), ("chr1", 1)])
            for content, extra in [(row(pos=0), []), (row(pos=-1), ["--input-coordinate-base", "0"]),
                                   (row(pos=21), ["--reference-fai", str(fai)]),
                                   (row().replace("chr1", "chrX"), ["--reference-fai", str(fai)])]:
                run, _ = self.run_caller(tmp, "single", content + "\n", extra)
                self.assertNotEqual(run.returncode, 0)
                self.assertIn("ValueError", run.stderr)

    def test_filter_matches_quality(self):
        low = row("G", (3, 0, 0, 1, 3, 0, 0, 3))
        result = caller.BS_SNV_Caller_batch([low, row(pos=2)], params())
        fields = [line.split("\t") for line in result.vcf]
        self.assertEqual(int(fields[0][5]), 29)
        self.assertEqual(fields[0][6], "q30")
        self.assertGreaterEqual(int(fields[1][5]), 30)
        self.assertEqual(fields[1][6], "PASS")

    def test_failed_run_preserves_outputs_and_success_invalidates_indexes(self):
        with tempfile.TemporaryDirectory() as tmp:
            run, prefix = self.run_caller(tmp, "single", row() + "\n")
            self.assertEqual(run.returncode, 0, run.stderr)
            path = Path(str(prefix) + ".vcf.gz")
            original = path.read_bytes()
            pysam.tabix_index(str(path), preset="vcf", force=True)
            run, _ = self.run_caller(tmp, "single", row(counts=("bad", 0, 0, 0, 0, 0, 0, 0)) + "\n")
            self.assertNotEqual(run.returncode, 0)
            self.assertEqual(path.read_bytes(), original)
            self.assertTrue(Path(str(path) + ".tbi").exists())
            run, _ = self.run_caller(tmp, "single", row(pos=2) + "\n")
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertFalse(Path(str(path) + ".tbi").exists())
            self.assertEqual(list(Path(tmp).glob(".bsgenova-*")), [])

    def test_empty_output_is_valid_bgzf(self):
        with tempfile.TemporaryDirectory() as tmp:
            for content in ("", row(counts=(20, 0, 0, 0, 20, 0, 0, 0)) + "\n"):
                run, prefix = self.run_caller(tmp, "single", content)
                self.assertEqual(run.returncode, 0, run.stderr)
                with pysam.VariantFile(str(prefix) + ".vcf.gz") as handle:
                    self.assertEqual(list(handle), [])

    def test_bedgraph_coordinates_on_both_strands(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fasta = tmp / "ref.fa"
            fasta.write_text(">chr1\nACGACGA\n")
            pysam.faidx(str(fasta))
            bam = tmp / "reads.bam"
            with pysam.AlignmentFile(str(bam), "wb", header={
                    "HD": {"VN": "1.0", "SO": "coordinate"},
                    "SQ": [{"SN": "chr1", "LN": 7}]}) as handle:
                for flag in (0, 16):
                    read = pysam.AlignedSegment()
                    read.query_name = "read" + str(flag)
                    read.query_sequence = "ACGACGA"
                    read.flag = flag
                    read.reference_id = 0
                    read.reference_start = 0
                    read.mapping_quality = 60
                    read.cigar = [(0, 7)]
                    read.query_qualities = pysam.qualitystring_to_array("IIIIIII")
                    handle.write(read)
            pysam.index(str(bam))
            for base in (0, 1):
                bed = tmp / (str(base) + ".bed")
                run = subprocess.run([
                    sys.executable, str(ROOT / "bsextractor.py"),
                    "-b", str(bam), "-g", str(fasta), "--output-bed", str(bed),
                    "--coordinate-base", str(base), "--batch-size", "2"],
                    capture_output=True, text=True, timeout=30)
                self.assertEqual(run.returncode, 0, run.stderr)
                intervals = [tuple(map(int, line.split()[1:3]))
                             for line in bed.read_text().splitlines()[1:]]
                self.assertEqual(intervals, [(1, 2), (2, 3), (4, 5), (5, 6)])


if __name__ == "__main__":
    unittest.main()
