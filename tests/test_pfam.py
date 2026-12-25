"""PF00512 流程的轻量回归测试；不需要下载数据或调用 MMseqs2。"""

import csv
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pfam
import verify_pfam


class PfamPipelineTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.source = self.root / "input.sto"
        # 10 条唯一序列、1 条完全重复、1 条模糊序列、1 条空序列。
        aligned = ["A.C", "A.D", "A.E", "A.F", "A.G", "A.H", "A.K", "A.L", "A.M", "A.N", "a.c", "A.X", "..."]
        lines = ["# STOCKHOLM 1.0", f"#=GF SQ {len(aligned)}"]
        for i, sequence in enumerate(aligned, 1):
            lines.append(f"P{i:05d}/1-2 {sequence}")
        lines.append("//")
        self.source.write_text("\n".join(lines) + "\n", encoding="ascii")
        self.preprocess = self.root / "preprocess"
        self.summary = pfam.preprocess(self.source, self.preprocess)
        self.cluster = self.root / "cluster"
        self.cluster.mkdir()
        unique = list(pfam.read_fasta(self.preprocess / "unique.fasta"))
        pairs = []
        for i in range(0, 10, 2):
            pairs.extend([(unique[i], unique[i]), (unique[i], unique[i + 1])])
        with (self.cluster / "clusters_cluster.tsv").open("w", newline="") as handle:
            csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(pairs)

    def tearDown(self):
        self.temp.cleanup()

    def test_preprocess_accounts_for_every_record(self):
        self.assertEqual(self.summary["counts"]["raw_records"], 13)
        self.assertEqual(self.summary["counts"]["unique_sequences"], 10)
        self.assertEqual(self.summary["counts"]["duplicate_records"], 1)
        self.assertEqual(self.summary["counts"]["excluded_records"], 2)
        rows = pfam.read_csv(self.preprocess / "records.tsv")
        self.assertEqual(rows[10]["status"], "duplicate")
        self.assertEqual(rows[10]["representative_id"], rows[0]["record_id"])
        self.assertEqual(rows[10]["sequence"], "AC")
        self.assertEqual(rows[11]["reason"], "ambiguous:X")
        self.assertEqual(rows[12]["reason"], "empty_after_ungap")
        self.assertEqual(len(pfam.read_fasta(self.preprocess / "unique.fasta")), 10)
        self.assertIn("\t", (self.preprocess / "records.tsv").read_text(encoding="utf-8").splitlines()[0])

    def test_split_is_deterministic_and_verifies_all_records(self):
        with patch.object(pfam, "SIZES", (1, 2, 3)):
            first = self.root / "split1"
            second = self.root / "split2"
            summary1 = pfam.split(self.preprocess, self.cluster, first, 42)
            summary2 = pfam.split(self.preprocess, self.cluster, second, 42)
            self.assertEqual(summary1, summary2)
            check = pfam.verify(self.preprocess, self.cluster, first)
            self.assertEqual(check["status"], "passed")
            self.assertEqual(check["raw_records_accounted"], 13)
            self.assertEqual(check["excluded_records_retained"], 2)
            self.assertEqual(sum(summary1["split_unique_counts"].values()), 10)
            for name in ["unique_splits.tsv", "all_records.tsv", "train_all.fasta", "train_1.fasta", "train_2.fasta", "train_3.fasta"]:
                self.assertEqual(hashlib.sha256((first / name).read_bytes()).digest(), hashlib.sha256((second / name).read_bytes()).digest())
            rows = pfam.read_csv(first / "all_records.tsv")
            self.assertEqual(rows[10]["cluster_id"], rows[0]["cluster_id"])
            self.assertEqual(rows[10]["split"], rows[0]["split"])
            self.assertEqual(rows[11]["split"], "excluded")
            self.assertEqual(rows[12]["split"], "excluded")

    def test_independent_verifier_reads_csv_and_mmseqs_tsv(self):
        run = self.root / "run"
        (run / "preprocess").mkdir(parents=True)
        (run / "cluster").mkdir()
        for name in ["records.tsv", "unique.fasta", "preprocess_summary.json"]:
            (run / "preprocess" / name).write_bytes((self.preprocess / name).read_bytes())
        for name in ["clusters_cluster.tsv"]:
            (run / "cluster" / name).write_bytes((self.cluster / name).read_bytes())
        (run / "cluster/command.json").write_text("[]\n")
        (run / "cluster/mmseqs.log").write_text("test fixture\n")
        unique = pfam.read_fasta(self.preprocess / "unique.fasta")
        reps = sorted({line.split("\t")[0] for line in (self.cluster / "clusters_cluster.tsv").read_text().splitlines()})
        pfam.fasta(run / "cluster/clusters_rep_seq.fasta", ((name, unique[name]) for name in reps))
        all_records = [(name, unique[name]) for name in unique]
        all_records.extend((rep, unique[rep]) for rep in reps)
        pfam.fasta(run / "cluster/clusters_all_seqs.fasta", all_records)
        with patch.object(pfam, "SIZES", (1, 2, 3)), patch.object(verify_pfam, "SIZES", (1, 2, 3)):
            pfam.split(self.preprocess, self.cluster, run / "split", 42)
            (run / "manifest.json").write_text("{}\n")
            argv = ["verify_pfam.py", "--input", str(self.source), "--run-dir", str(run)]
            with patch.object(sys, "argv", argv):
                verify_pfam.main()
        result = json.loads((run / "split/independent_verification.json").read_text())
        self.assertEqual(result["status"], "passed")
        self.assertEqual(result["source_records"], 13)
        self.assertEqual(result["unique_sequences"], 10)
        self.assertEqual(result["clusters"], 5)

    def test_cluster_membership_must_be_complete(self):
        lines = (self.cluster / "clusters_cluster.tsv").read_text().splitlines()
        (self.cluster / "clusters_cluster.tsv").write_text("\n".join(lines[:-1]) + "\n")
        with patch.object(pfam, "SIZES", (1, 2, 3)):
            with self.assertRaisesRegex(ValueError, "一一对应"):
                pfam.split(self.preprocess, self.cluster, self.root / "bad", 42)

    def test_duplicate_stockholm_id_is_rejected(self):
        text = self.source.read_text()
        text = text.replace("P00002/1-2", "P00001/1-2").replace("#=GF SQ 13", "#=GF SQ 13")
        self.source.write_text(text)
        with self.assertRaisesRegex(ValueError, "ID 重复"):
            pfam.preprocess(self.source, self.root / "bad_duplicate")

    def test_nonempty_output_requires_force(self):
        target = self.root / "occupied"
        target.mkdir()
        (target / "keep.txt").write_text("keep")
        with self.assertRaises(FileExistsError):
            pfam.prepare_output(target, False)
        self.assertEqual((target / "keep.txt").read_text(), "keep")


if __name__ == "__main__":
    unittest.main()
