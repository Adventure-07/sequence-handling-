import io
from pathlib import Path
import tempfile
import unittest

from fasta_stats import analyze_fasta_file, compute_stats, format_report, main, parse_fasta


class TestFastaStats(unittest.TestCase):
    def test_parse_multiline_and_lowercase(self) -> None:
        content = (
            ">seq1 Human beta globin\n"
            "acgt\n"
            "GGCC\n\n"
            ">seq2\n"
            "atatat\n"
        )
        records = list(parse_fasta(io.StringIO(content)))
        self.assertEqual(len(records), 2)
        self.assertEqual(records[0].seq_id, "seq1")
        self.assertEqual(records[0].description, "Human beta globin")
        self.assertEqual(records[0].sequence, "ACGTGGCC")
        self.assertEqual(records[1].seq_id, "seq2")
        self.assertEqual(records[1].description, "")
        self.assertEqual(records[1].sequence, "ATATAT")

    def test_parse_rejects_sequence_before_header(self) -> None:
        with self.assertRaises(ValueError):
            list(parse_fasta(io.StringIO("ACGT\n>seq1\nACGT\n")))

    def test_parse_rejects_empty_header(self) -> None:
        with self.assertRaises(ValueError):
            list(parse_fasta(io.StringIO(">   \nACGT\n")))

    def test_compute_stats_with_ambiguous_base(self) -> None:
        stats = compute_stats("seqA", "desc", "ACGTNN")
        self.assertEqual(stats.length, 6)
        self.assertEqual(stats.gc_count, 2)
        self.assertAlmostEqual(stats.gc_percent, 33.333333, places=4)
        self.assertEqual(
            stats.composition,
            {"A": 1, "C": 1, "G": 1, "T": 1, "N": 2},
        )

    def test_compute_stats_empty_sequence(self) -> None:
        stats = compute_stats("empty", "", "")
        self.assertEqual(stats.length, 0)
        self.assertEqual(stats.gc_count, 0)
        self.assertEqual(stats.gc_percent, 0.0)
        self.assertEqual(stats.composition, {"A": 0, "C": 0, "G": 0, "T": 0})

    def test_analyze_file_and_cli_output(self) -> None:
        fasta_text = ">s1 first\nGGCC\n>s2 second\nAATT\n"
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta_path = tmp / "sample.fasta"
            out_path = tmp / "report.txt"
            fasta_path.write_text(fasta_text, encoding="utf-8")

            per_seq, summary = analyze_fasta_file(fasta_path)
            self.assertEqual(len(per_seq), 2)
            self.assertEqual(summary.length, 8)
            self.assertEqual(summary.gc_count, 4)
            self.assertAlmostEqual(summary.gc_percent, 50.0)

            exit_code = main([str(fasta_path), "--output", str(out_path)])
            self.assertEqual(exit_code, 0)
            report = out_path.read_text(encoding="utf-8")
            self.assertIn("s1 - first", report)
            self.assertIn("Overall GC   : 50.00%", report)

    def test_cli_missing_file_returns_nonzero(self) -> None:
        self.assertEqual(main(["nonexistent_file.fasta"]), 1)

    def test_format_report_contains_all_fields(self) -> None:
        s1 = compute_stats("id1", "test seq", "ACGT")
        report = format_report("test.fa", [s1], s1)
        self.assertIn("Length     : 4 bp", report)
        self.assertIn("GC content : 50.00%", report)
        self.assertIn("A:        1 ( 25.00%)", report)


if __name__ == "__main__":
    unittest.main()
