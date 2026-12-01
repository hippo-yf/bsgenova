"""Compatibility checks for the optional streaming gzip accelerator."""
import gzip
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pysam
import bsio
import bsgenova
import bsextractor
import test_regressions
from test_regressions import row


class CompressionTests(unittest.TestCase):
    def backends(self):
        return ("stdlib", "isal") if bsio.igzip is not None else ("stdlib",)

    def test_round_trip_and_standard_gzip_reader(self):
        payload = "chr1\tC\t42\n" * 10000
        with tempfile.TemporaryDirectory() as tmp:
            for writer in self.backends():
                path = Path(tmp) / (writer + ".gz")
                with bsio.open_gzip(path, "wt", writer) as handle:
                    for offset in range(0, len(payload), 137):
                        handle.write(payload[offset:offset+137])
                with gzip.open(path, "rt") as handle:
                    self.assertEqual(handle.read(), payload)
                for reader in self.backends():
                    with bsio.open_gzip(path, "rt", reader) as handle:
                        self.assertEqual(handle.read(), payload)

    def test_multimember_empty_and_corrupt_streams(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.gz"
            members = gzip.compress(b"first\n") + gzip.compress(b"") + gzip.compress(b"last\n")
            for backend in self.backends():
                path.write_bytes(members)
                with bsio.open_gzip(path, "rt", backend) as handle:
                    self.assertEqual(list(handle), ["first\n", "last\n"])
                path.write_bytes(gzip.compress(b""))
                with bsio.open_gzip(path, "rb", backend) as handle:
                    self.assertEqual(handle.read(), b"")
                corrupt = bytearray(members)
                corrupt[-8] ^= 1
                for data in (members[:-8], bytes(corrupt)):
                    path.write_bytes(data)
                    with self.assertRaises((OSError, EOFError)):
                        with bsio.open_gzip(path, "rb", backend) as handle:
                            handle.read()

    def test_bgzf_input_is_readable_by_both_backends(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp) / "input.gz")
            payload = (row() + "\n") * 5000
            with pysam.BGZFile(path, "w") as handle:
                handle.write(payload.encode())
            for backend in self.backends():
                reader = bsgenova.LineFile(path, 333, backend)
                try:
                    count = 0
                    while True:
                        batch = next(reader)
                        if batch is None:
                            break
                        count += len(batch)
                    self.assertEqual(count, 5000)
                finally:
                    reader.close()

    def test_optional_dependency_fallback(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(bsio, "igzip", None):
            path = Path(tmp) / "fallback.gz"
            with bsio.open_gzip(path, "wt") as handle:
                handle.write("fallback\n")
            with gzip.open(path, "rt") as handle:
                self.assertEqual(handle.read(), "fallback\n")
            with self.assertRaisesRegex(ImportError, "fastgzip"):
                bsio.open_gzip(path, "rt", "isal")
            with self.assertRaises(ValueError):
                bsio.open_gzip(path, "rt", "invalid")

    def test_extractor_gzip_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            for backend in self.backends():
                path = str(Path(tmp) / (backend + ".gz"))
                with bsextractor.myOpenFile(path, backend) as handle:
                    handle.write(row() + "\n")
                reader = bsgenova.LineFile(path, 2, backend)
                try:
                    self.assertEqual(next(reader), [row()])
                    self.assertIsNone(next(reader))
                finally:
                    reader.close()

    def test_caller_backends_produce_identical_records(self):
        harness = test_regressions.RegressionTests()
        with tempfile.TemporaryDirectory() as tmp:
            outputs = []
            for backend in self.backends():
                run, prefix = harness.run_caller(tmp, "ordered", row() + "\n" + row(pos=2) + "\n",
                                                  ["--gzip-backend", backend])
                self.assertEqual(run.returncode, 0, run.stderr)
                with gzip.open(str(prefix) + ".vcf.gz", "rt") as handle:
                    outputs.append([line for line in handle if not line.startswith(("##source=", "##fileDate="))])
            self.assertTrue(all(output == outputs[0] for output in outputs))
