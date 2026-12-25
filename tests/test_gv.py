"""GV 校验、A3M 检查与独立复核器的回归测试。"""

import csv
from pathlib import Path
import sys
import tempfile
import unittest
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import gv
import verify_gv


class GvValidationTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def test_verify_gv_zip_checks_crc_and_design_files(self):
        design = self.root / "design"
        (design / "data").mkdir(parents=True)
        (design / "data/GvpA.fasta").write_text(">a1\nACDE\n", encoding="utf-8")
        (design / "notes.txt").write_text("ok\n", encoding="utf-8")
        zip_path = self.root / "gv.zip"
        with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("gv/design/data/GvpA.fasta", ">a1\nACDE\n")
            zf.writestr("gv/design/notes.txt", "ok\n")
        info = verify_gv.verify_gv_zip(zip_path, design)
        self.assertTrue(info["crc_ok"])
        self.assertEqual(info["design_files_checked"], 2)
        self.assertEqual(info["design_sha256_mismatches"], 0)

        # 内容被改动时应抛出断言失败
        (design / "notes.txt").write_text("tampered\n", encoding="utf-8")
        with self.assertRaises(AssertionError):
            verify_gv.verify_gv_zip(zip_path, design)

    def test_output_sha256_not_empty_under_work_parent_dir(self):
        # 复现并回归验证：当 run_dir 位于 work/ 下时，只排除相对路径内的 work/，不排除 run_dir 本身的产物
        run_dir = self.root / "data/work/gv_v1"
        (run_dir / "validation").mkdir(parents=True)
        (run_dir / "gvpa_split/work/tmp_sub").mkdir(parents=True)
        (run_dir / "validation/file_summary.csv").write_text("family\nGvpA\n", encoding="utf-8")
        (run_dir / "gvpa_split/train.fasta").write_text(">s1\nACDE\n", encoding="utf-8")
        (run_dir / "gvpa_split/work/tmp_sub/scratch.txt").write_text("ignore\n", encoding="utf-8")
        (run_dir / "independent_verification.json").write_text("{}\n", encoding="utf-8")

        hashed = verify_gv.collect_output_sha256(run_dir)
        self.assertIn("validation/file_summary.csv", hashed)
        self.assertIn("gvpa_split/train.fasta", hashed)
        self.assertNotIn("gvpa_split/work/tmp_sub/scratch.txt", hashed)
        self.assertNotIn("independent_verification.json", hashed)

    def test_read_fasta_and_zero_fill_csv(self):
        fasta = self.root / "sample.fasta"
        fasta.write_text(">id1 desc\nACDE\nFGHI\n>id2\nKLMN\n", encoding="utf-8")
        records = gv.read_fasta(fasta)
        self.assertEqual(len(records), 2)
        self.assertEqual(records[0]["record_id"], "id1")
        self.assertEqual(records[0]["sequence"], "ACDEFGHI")

        out_csv = self.root / "summary.csv"
        gv.write_csv(out_csv, ["family", "empty_header"], [{"family": "GvpA", "empty_header": 0}])
        with out_csv.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[0]["empty_header"], "0")


if __name__ == "__main__":
    unittest.main()
