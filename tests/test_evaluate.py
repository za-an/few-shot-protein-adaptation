"""评测指标、防覆盖与批量清单的确定性测试。"""

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import evaluate
import evaluate_manifest


def load_pf00741_public_cc0_sample(sto_path: Path, target_prefix: str = "GVPA1_HALSA/") -> tuple[str, str]:
    """从公开 CC0 1.0 许可的 Pfam PF00741.25（data/pfam/PF00741.full.sto）读取一条公开结构域序列。

    来源：EMBL-EBI InterPro / Pfam PF00741.25（Gas_vesicle），https://www.ebi.ac.uk/interpro/entry/pfam/PF00741/
    许可：原始 Pfam 数据按 CC0 1.0 发布（详见 data/pfam/DISTRIBUTION.txt）。
    """
    with sto_path.open(encoding="ascii") as handle:
        for line in handle:
            if line.startswith(target_prefix):
                name, aligned = line.split()
                return name, aligned.replace(".", "").replace("-", "").upper()
    raise ValueError(f"未在 {sto_path} 中找到 {target_prefix}")


class EvaluateTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def write(self, name, records):
        path = self.root / name
        with path.open("w", encoding="utf-8") as handle:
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

    def test_evaluate_force_preserves_existing_output_on_bad_input_and_foreign_file(self):
        out_dir = self.root / "eval_existing"
        out_dir.mkdir()
        existing_metrics = out_dir / "metrics.json"
        existing_metrics.write_text('{"status": "complete"}\n', encoding="utf-8")
        sentinel = existing_metrics.read_bytes()

        # 1) 输入文件缺失时开启 --force 也不得清空旧结果
        missing_q = self.root / "missing.fasta"
        train = self.write("t.fasta", [("t1", "ACDE")])
        argv_missing = [
            "evaluate.py", "--query", str(missing_q), "--training", str(train),
            "--hmm", str(missing_q), "--output-dir", str(out_dir),
            "--dataset", "GvpA", "--strategy", "smoke", "--sample-size", "1", "--seed", "1",
            "--skip-hmm", "--force",
        ]
        with patch.object(sys, "argv", argv_missing):
            with self.assertRaises(SystemExit) as ctx:
                evaluate.main()
            self.assertNotEqual(ctx.exception.code, 0)
        self.assertEqual(existing_metrics.read_bytes(), sentinel)

        # 2) 目录混有无关文件时拒绝 --force 覆盖且保留所有文件
        foreign = out_dir / "user_note.txt"
        foreign.write_text("keep\n", encoding="utf-8")
        valid_q = self.write("q.fasta", [("q1", "ACDE")])
        argv_foreign = [
            "evaluate.py", "--query", str(valid_q), "--training", str(train),
            "--hmm", str(valid_q), "--output-dir", str(out_dir),
            "--dataset", "GvpA", "--strategy", "smoke", "--sample-size", "1", "--seed", "1",
            "--skip-hmm", "--force",
        ]
        with patch.object(sys, "argv", argv_foreign):
            with self.assertRaisesRegex(ValueError, "非本任务产出文件"):
                evaluate.main()
        self.assertEqual(foreign.read_text(encoding="utf-8"), "keep\n")
        self.assertEqual(existing_metrics.read_bytes(), sentinel)

    def test_manifest_rejects_duplicates_and_preserves_existing_log_and_summary(self):
        out_root = self.root / "batch_out"
        out_root.mkdir()
        existing_log = out_root / "GvpA_smoke_1_42.log"
        existing_log.write_text("original log 15", encoding="utf-8")
        existing_summary = out_root / "summary.csv"
        existing_summary.write_text("dataset,status\nGvpA,complete\n", encoding="utf-8")
        log_sha = hashlib.sha256(existing_log.read_bytes()).hexdigest()
        summary_sha = hashlib.sha256(existing_summary.read_bytes()).hexdigest()

        # 1) 清单内重复编号在启动前被拒绝
        dup_manifest = self.root / "dup.csv"
        dup_manifest.write_text(
            "query,training,hmm,dataset,strategy,sample_size,seed\n"
            "q.fasta,t.fasta,h.hmm,GvpA,smoke,1,42\n"
            "q.fasta,t.fasta,h.hmm,GvpA,smoke,1,42\n",
            encoding="utf-8",
        )
        fresh_root = self.root / "fresh_out"
        with self.assertRaisesRegex(ValueError, "重复运行标识"):
            evaluate_manifest.plan_runs(dup_manifest, fresh_root)

        # 2) 重复提交到已有目录（含旧日志和 summary.csv）时失败，原日志和汇总 SHA-256 不变
        single_manifest = self.root / "single.csv"
        single_manifest.write_text(
            "query,training,hmm,dataset,strategy,sample_size,seed\n"
            "missing_q.fasta,missing_t.fasta,missing_h.hmm,GvpA,smoke,1,42\n",
            encoding="utf-8",
        )
        script = Path(__file__).resolve().parents[1] / "src/evaluate_manifest.py"
        proc = subprocess.run(
            [sys.executable, str(script), "--manifest", str(single_manifest), "--output-root", str(out_root)],
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual(hashlib.sha256(existing_log.read_bytes()).hexdigest(), log_sha)
        self.assertEqual(hashlib.sha256(existing_summary.read_bytes()).hexdigest(), summary_sha)

        # 3) 即使删除 summary.csv 仅保留旧日志，重跑失败时原日志依然不被截断
        existing_summary.unlink()
        proc2 = subprocess.run(
            [sys.executable, str(script), "--manifest", str(single_manifest), "--output-root", str(out_root)],
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(proc2.returncode, 0)
        self.assertEqual(hashlib.sha256(existing_log.read_bytes()).hexdigest(), log_sha)

    def test_end_to_end_with_hmmer_and_single_record_manifest(self):
        repo_root = Path(__file__).resolve().parents[1]
        hmm_path = repo_root / "data/pfam/PF00741.hmm.gz"
        sto_path = repo_root / "data/pfam/PF00741.full.sto"
        if not hmm_path.is_file() or not sto_path.is_file() or shutil.which("hmmsearch") is None or shutil.which("hmmpress") is None:
            self.skipTest("缺少本地 PF00741 公开文件或 HMMER（hmmpress/hmmsearch），跳过 HMMER 集成测试")
        # 使用公开 CC0 1.0 许可的 Pfam PF00741.25 结构域序列（GVPA1_HALSA/8-46），不引用课程原包样本
        _, public_pf00741_seq = load_pf00741_public_cc0_sample(sto_path)
        query = self.write("single_q.fasta", [("q1", public_pf00741_seq)])
        training = self.write("t.fasta", [("t1", public_pf00741_seq), ("t2", "ACDEFGHIKLMNPQRSTVWY")])
        manifest = self.root / "manifest.csv"
        manifest.write_text(
            "query,training,hmm,dataset,strategy,sample_size,seed\n"
            f"{query},{training},{hmm_path},PF00741,smoke,1,42\n",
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
        metrics = json.loads((out_root / "PF00741_smoke_1_42/metrics.json").read_text(encoding="utf-8"))
        self.assertEqual(metrics["status"], "complete")
        self.assertEqual(metrics["hmm"]["evaluated_records"], 1)
        self.assertEqual(metrics["hmm"]["hmm_pass_records"], 1)
        self.assertEqual(metrics["pairwise"]["pair_count"], 0)
        self.assertEqual(metrics["nearest_training"]["training_exact_reproduction_records"], 1)


if __name__ == "__main__":
    unittest.main()
