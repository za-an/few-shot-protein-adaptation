"""评测指标的确定性测试。"""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import evaluate


class EvaluateTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def write(self, name, records):
        path = self.root / name
        with path.open("w") as handle:
            for record_id, sequence in records:
                handle.write(f">{record_id}\n{sequence}\n")
        return path

    def test_alignment_identity_and_exact_match(self):
        aligner = evaluate.make_aligner()
        self.assertEqual(evaluate.alignment_matches(aligner, "ACDE", "ACDE"), (4, 4))
        self.assertEqual(evaluate.alignment_matches(aligner, "AAAA", "WWWW"), (0, 0))
        query = self.write("q.fasta", [("q1", "ACDE"), ("q2", "ACDE"), ("q3", "WWWW")])
        training = self.write("t.fasta", [("t1", "ACDE"), ("t2", "CCCC")])
        result = evaluate.nearest_metrics(query, training, self.root / "nearest")
        self.assertEqual(result["training_exact_reproduction_records"], 2)
        self.assertEqual(result["training_exact_reproduction_rate"], 2 / 3)
        self.assertEqual(result["nearest_neighbor_stats"]["max"], 1.0)
        self.assertEqual(result["nearest_neighbor_stats"]["min"], 0.0)

    def test_pairwise_duplicate_and_length_stats(self):
        query = self.write("q.fasta", [("q1", "ACDE"), ("q2", "ACDE"), ("q3", "WWWW")])
        result = evaluate.pairwise_metrics(query, self.root / "pairs")
        self.assertEqual(result["pair_count"], 3)
        self.assertEqual(result["pairwise_identity_stats"]["max"], 1.0)
        self.assertEqual(result["pairwise_identity_stats"]["min"], 0.0)
        self.assertEqual(result["pairwise_identity_stats"]["mean"], 1 / 3)
        self.assertEqual(evaluate.stats([1, 2, 3, 4])["q25"], 1.75)
        self.assertEqual(evaluate.stats([1, 2, 3, 4])["q75"], 3.25)

    def test_duplicate_ids_are_rejected(self):
        query = self.write("q.fasta", [("q1", "ACDE"), ("q1", "AAAA")])
        with self.assertRaisesRegex(ValueError, "必须唯一"):
            evaluate.read_fasta(query)

    def test_non_blosum62_characters_do_not_crash_alignment(self):
        aligner = evaluate.make_aligner()
        matches, aligned = evaluate.alignment_matches(aligner, "ACDEUFGHI", "ACDEOFGHI")
        self.assertEqual(matches, 8)
        self.assertEqual(aligned, 9)
        matches_same, aligned_same = evaluate.alignment_matches(aligner, "ACDEUFGHI", "ACDEUFGHI")
        self.assertEqual(matches_same, 9)
        self.assertEqual(aligned_same, 9)

    def test_repetitive_collapsed_sequences_do_not_overflow(self):
        aligner = evaluate.make_aligner()
        left = ("WWWW" + "AAAA") * 40
        right = ("WWWW" + "AAA") * 40
        matches, aligned = evaluate.alignment_matches(aligner, left, right)
        self.assertGreater(matches, 0)
        self.assertLessEqual(matches, min(len(left), len(right)))
        self.assertLessEqual(aligned, max(len(left), len(right)))

    def test_end_to_end_with_hmmer_and_single_record_manifest(self):
        repo_root = Path(__file__).resolve().parents[1]
        hmm_path = repo_root / "data/pfam/PF00741.hmm.gz"
        if not hmm_path.is_file():
            self.skipTest("缺少本地 PF00741.hmm.gz，跳过 HMMER 集成测试")
        # 单条序列测试：验证 HMMER 完整路径 + evaluate_manifest 对 0 序列对留空处理
        gvpa_seq = "MAQPDSSGLAEVLDRVLDKGVVVDVWARVSLVGIEILTVEARVVAASVDTFLHYAEEIAKIEQAELTAGAEAAPEA"
        query = self.write("single_q.fasta", [("q1", gvpa_seq)])
        training = self.write("t.fasta", [("t1", gvpa_seq), ("t2", "ACDEFGHIKLMNPQRSTVWY")])
        manifest = self.root / "manifest.csv"
        manifest.write_text(
            "query,training,hmm,dataset,strategy,sample_size,seed\n"
            f"{query},{training},{hmm_path},GvpA,smoke,1,42\n",
            encoding="utf-8",
        )
        out_root = self.root / "eval_out"
        subprocess.run(
            [sys.executable, str(repo_root / "src/evaluate_manifest.py"), "--manifest", str(manifest), "--output-root", str(out_root), "--threads", "2"],
            check=True,
            capture_output=True,
            text=True,
        )
        summary_lines = (out_root / "summary.csv").read_text(encoding="utf-8").splitlines()
        self.assertEqual(len(summary_lines), 2)
        metrics = json.loads((out_root / "GvpA_smoke_1_42/metrics.json").read_text(encoding="utf-8"))
        self.assertEqual(metrics["status"], "complete")
        self.assertEqual(metrics["hmm"]["evaluated_records"], 1)
        self.assertEqual(metrics["hmm"]["hmm_pass_records"], 1)
        self.assertEqual(metrics["pairwise"]["pair_count"], 0)
        self.assertEqual(metrics["nearest_training"]["training_exact_reproduction_records"], 1)


if __name__ == "__main__":
    unittest.main()
