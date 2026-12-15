import csv
from pathlib import Path
from random import Random
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import baseline as b
from benchmark import bench, diagnostics, write_csv
from cutoff_demo import condition
import spades_comparison
import spades_coverage


class SyntheticInputTests(unittest.TestCase):
    def test_seed_and_four_identical_replacements(self):
        dna = b.build_virtual_dna(1000, 60, 4, 42)
        self.assertEqual(dna, b.build_virtual_dna(1000, 60, 4, 42))
        self.assertNotEqual(dna, b.build_virtual_dna(1000, 60, 4, 43))
        self.assertEqual(len(dna), 1000)
        starts = [152, 364, 576, 788]
        self.assertEqual(len({dna[i:i + 60] for i in starts}), 1)

    def test_seeded_reads_cover_both_ends(self):
        dna = b.build_virtual_dna(1000, seed=42)
        reads = b.generate_reads(dna, 200, 100, 0, 1000)
        self.assertEqual(reads, b.generate_reads(dna, 200, 100, 0, 1000))
        self.assertEqual(len(reads), 200)
        self.assertTrue(all(len(r) == 100 and r in dna for r in reads))
        self.assertIn(dna[:100], reads)
        self.assertIn(dna[-100:], reads)

    def test_cutoff_design(self):
        for count in (9, 10, 11):
            reference, reads = condition(count)
            self.assertCountEqual(reads, [reference[i * 8:i * 8 + 16] for i in range(count)])


class AssemblyTests(unittest.TestCase):
    def test_overlap_against_direct_definition(self):
        rng = Random(19)
        for _ in range(100):
            left = "".join(rng.choices("AC", k=rng.randrange(10)))
            right = "".join(rng.choices("AC", k=rng.randrange(10)))
            expected = max((n for n in range(2, min(len(left), len(right)) + 1)
                            if left[-n:] == right[:n]), default=0)
            self.assertEqual(b.overlap_len(left, right, 2), expected)

    def test_exhaustive_and_greedy(self):
        reads = ["GTTAC", "CTGTT", "ACCTG"]
        self.assertEqual(b.exhaustive_overlap_assembly(reads), ["ACCTGTTAC"])
        self.assertEqual(b.naive_overlap_assembly(reads + ["GTTA", "ACCTG"], 2),
                         ["ACCTGTTAC"])
        self.assertEqual(b.naive_overlap_assembly(["AAA", "CCC"], 2), ["AAA", "CCC"])

    def test_eulerian_trail_and_duplicate_edges(self):
        reads = ["ATGC", "GCGT", "ATGC"]
        self.assertEqual(b.debruijn_assembly(reads, k=3), ["ATGCGT"])
        words = b.kmer_set(reads, 3)
        graph, _ = b.debruijn_graph(words)
        self.assertEqual(sum(map(len, graph.values())), 4)
        self.assertEqual(b.debruijn_assembly(["ATATAT"], k=3), ["ATAT"])

    def test_branching_and_disconnected_graphs(self):
        self.assertEqual(b.debruijn_assembly(["ATGC", "ATGT"], k=3), ["ATG", "TGC", "TGT"])
        self.assertEqual(b.debruijn_assembly(["ACGA", "TTT"], k=3), ["ACGA", "TTT"])
        self.assertEqual(b.debruijn_assembly(["AC"], k=3), [])
        self.assertEqual(diagnostics(["ATGC", "ATGT"], "ATGCT", 3),
                         dict(missing_reference_kmers=1, weak_components=1, branch_nodes=1))
        self.assertEqual(diagnostics(["ACGA", "TTT"], "ACGATTT", 3)["weak_components"], 2)

    def test_reference_is_only_used_for_scoring(self):
        reads = ["TAG"]
        received = []

        def assembler(inputs, *, k):
            received.append((inputs, k))
            return ["TAG"]

        self.assertEqual(bench(assembler, reads, "TAG", k=2)["exact"], 1)
        self.assertEqual(bench(assembler, reads, "CTA", k=2)["exact"], 0)
        self.assertEqual(received, [(reads, 2)] * 4)
        self.assertEqual(spades_comparison.score("CTA", ["TAG"])["exact"], 1)

    def test_csv_empty_field_and_fasta_roundtrip(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            write_csv(root / "stats.csv", [{"status": "ok", "exact": 1}, {"status": "timeout"}])
            with (root / "stats.csv").open(newline="", encoding="utf-8") as stream:
                self.assertEqual(list(csv.DictReader(stream))[-1],
                                 {"status": "timeout", "exact": ""})
            spades_comparison.fasta(root / "reads.fasta", ["ATCG", "AACG"])
            self.assertEqual(spades_comparison.read_fasta(root / "reads.fasta"), ["ATCG", "AACG"])


if __name__ == "__main__":
    unittest.main()
