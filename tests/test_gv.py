"""GV 校验、A3M 检查、跨平台路径键与独立复核器的回归测试。"""

import csv
from pathlib import Path
import subprocess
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
        (design / "data/GvpA.fasta").write_bytes(b">a1\nACDE\n")
        (design / "notes.txt").write_bytes(b"ok\n")
        zip_path = self.root / "gv.zip"
        with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("gv/design/data/GvpA.fasta", b">a1\nACDE\n")
            zf.writestr("gv/design/notes.txt", b"ok\n")
        info = verify_gv.verify_gv_zip(zip_path, design)
        self.assertTrue(info["crc_ok"])
        self.assertEqual(info["design_files_checked"], 2)
        self.assertEqual(info["design_sha256_mismatches"], 0)

        # 内容被改动时应抛出显式 ValueError（不依赖 assert，-O 下同样生效）
        (design / "notes.txt").write_text("tampered\n", encoding="utf-8")
        with self.assertRaises(ValueError):
            verify_gv.verify_gv_zip(zip_path, design)

    def test_output_sha256_not_empty_under_work_parent_dir(self):
        # 复现并回归验证：当 run_dir 位于 work/ 下时，只排除相对路径内的 work/，且跨平台统一使用 POSIX 正斜杠键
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
        self.assertTrue(all("\\" not in key for key in hashed))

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

    def test_gv_force_rejects_foreign_file_without_deleting(self):
        target = self.root / "gv_out"
        target.mkdir()
        foreign = target / "manual_notes.txt"
        foreign.write_text("keep me\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "非本任务产出文件"):
            gv.validate_output_target(target, True, gv.FULL_OWNED_TOP, gv.FULL_OWNED_SUB)
        self.assertEqual(foreign.read_text(encoding="utf-8"), "keep me\n")

    def test_verify_gv_fails_in_normal_and_optimized_mode_without_passed_output(self):
        bad_input = self.root / "bad_gv_data"
        bad_input.mkdir()
        (bad_input / "GvpA.fasta").write_text(">a1\nACDE\n", encoding="utf-8")
        (bad_input / "natural_gvp.fasta").write_text(">a1\nZZZZ\n", encoding="utf-8")
        run_dir = self.root / "gv_run"
        run_dir.mkdir()
        out_json = run_dir / "independent_verification.json"
        script = Path(__file__).resolve().parents[1] / "src/verify_gv.py"
        for extra_flags in ([], ["-O"]):
            out_json.unlink(missing_ok=True)
            proc = subprocess.run(
                [sys.executable, *extra_flags, str(script), "--input-dir", str(bad_input), "--run-dir", str(run_dir)],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc.returncode, 0, f"flags={extra_flags} 应返回非零退出码")
            self.assertFalse(out_json.exists(), f"flags={extra_flags} 失败时不应写出 passed 文件")


if __name__ == "__main__":
    unittest.main()
