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

    def run_caller(self, tmp, mode, content):
        source = Path(tmp) / "input.txt"
        source.write_text(content)
        prefix = Path(tmp) / mode
        process, ordered = {"single": (1, "True"), "ordered": (2, "True"),
                            "unordered": (2, "False")}[mode]
        run = subprocess.run(
            [sys.executable, str(ROOT / "bsgenova.py"), "-i", str(source),
             "-o", str(prefix), "-P", str(process), "--keep-order", ordered,
             "--batch-size", "2", "--pool-upper-num", "1"],
            capture_output=True, text=True, timeout=30)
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
