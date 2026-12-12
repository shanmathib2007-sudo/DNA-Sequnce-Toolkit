"""Unit tests for sequence_analyzer."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from sequence_analyzer import analyze_sequence, build_report, read_fasta  # noqa: E402


def write_fasta(folder: str, text: str) -> Path:
    path = Path(folder) / "test.fa"
    path.write_text(text, encoding="utf-8")
    return path


class AnalyzeSequenceTests(unittest.TestCase):
    def test_base_counts_and_gc(self):
        result = analyze_sequence("AATTGGCC")
        self.assertEqual(result["length"], 8)
        for base in "ATGC":
            self.assertEqual(result["counts"][base], 2)
        self.assertAlmostEqual(result["gc_percent"], 50.0)

    def test_ambiguous_base_handling(self):
        result = analyze_sequence("AAGCNN")
        self.assertEqual(result["length"], 6)
        self.assertEqual(result["ambiguous_count"], 2)
        self.assertAlmostEqual(result["gc_percent"], 50.0)

    def test_all_ambiguous_gives_zero_gc(self):
        self.assertEqual(analyze_sequence("NNNN")["gc_percent"], 0.0)

    def test_gc_extremes(self):
        self.assertAlmostEqual(analyze_sequence("GCGC")["gc_percent"], 100.0)
        self.assertAlmostEqual(analyze_sequence("ATAT")["gc_percent"], 0.0)


class ReadFastaTests(unittest.TestCase):
    def test_multiple_records(self):
        with tempfile.TemporaryDirectory() as folder:
            records = read_fasta(write_fasta(folder, ">one\nATGC\n>two\nGGCC\n"))
        self.assertEqual(len(records), 2)
        self.assertEqual(records[1][1], "GGCC")

    def test_multiline_and_lowercase(self):
        with tempfile.TemporaryDirectory() as folder:
            records = read_fasta(write_fasta(folder, ">seq\nat gc\n\nggcc\n"))
        self.assertEqual(records, [("seq", "ATGCGGCC")])

    def test_invalid_symbol_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaisesRegex(ValueError, "unsupported symbols"):
                read_fasta(write_fasta(folder, ">bad\nATGX\n"))

    def test_sequence_before_header_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaisesRegex(ValueError, "before the first FASTA header"):
                read_fasta(write_fasta(folder, "ATGC\n"))

    def test_empty_file_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaisesRegex(ValueError, "No FASTA records"):
                read_fasta(write_fasta(folder, ""))

    def test_empty_record_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaisesRegex(ValueError, "contains no sequence"):
                read_fasta(write_fasta(folder, ">empty\n>next\nATGC\n"))

    def test_missing_file_rejected(self):
        with self.assertRaisesRegex(ValueError, "Cannot read input file"):
            read_fasta(Path("does_not_exist.fasta"))


class SampleDatasetTests(unittest.TestCase):
    def test_bundled_sample_matches_reference_report(self):
        root = Path(__file__).resolve().parent.parent
        records = read_fasta(root / "data" / "sequence.fasta")
        result = analyze_sequence(records[0][1])
        self.assertEqual(result["length"], 140)
        self.assertEqual(result["gc_count"], 73)
        self.assertEqual(f"{result['gc_percent']:.2f}", "52.14")

    def test_report_contains_expected_fields(self):
        report = build_report([("demo", "ATGC")], "demo.fa")
        self.assertIn("Total sequence length: 4 bp", report)
        self.assertIn("GC content: 50.00%", report)


if __name__ == "__main__":
    unittest.main()
