"""Regression tests for output publication. All inputs are temporary placeholders."""

from contextlib import contextmanager, redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import evaluate
import gv
import output_store
import pfam
import verify_gv
import verify_pfam


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def snapshot(root):
    return {p.relative_to(root): p.read_bytes() for p in root.rglob("*") if p.is_file()}


class OutputStoreTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.root = self.base / "run"
        self.manifest = self.root / "manifest.json"
        self.report = self.root / "independent_verification.json"
        self.params = {"threads": 12}
        write(self.manifest, json.dumps({"cluster_parameters": self.params}))

    @contextmanager
    def partial_update(self, module):
        """Exercise both real CLI commit paths with mocked producers."""
        source = self.base / (module.__name__ + "-input")
        shared = ["--output-dir", str(self.root), "--force"]
        checksum = hashlib.sha256(b"").hexdigest()
        if module is gv:
            for name in ("GvpA.fasta", "natural_gvp.fasta"):
                write(source / name, "")
            write(self.root / "gvpa_split/split_summary.json", json.dumps({
                "source_sha256": checksum, "split_counts": {}, "clusters": 0,
            }))
            write(self.report, '{"status":"passed"}')
            write(self.root / "validation/validation_summary.json", "old")
            argv = ["gv", "--validation-only", "--input-dir", str(source), *shared]

            def build(_, staging):
                write(staging / "validation_summary.json", "new")
                return {"counts": {}, "cross_family_unique_sequences": 0,
                        "gvpa_cross_family_exact_records": 0, "gvpa_shared_record_id_with_gvpj": 0}

            with patch.object(sys, "argv", argv), patch.object(gv, "validate_gv", build):
                yield
        else:
            write(source, "")
            for name in ("preprocess/unique.fasta", "preprocess/records.tsv", "cluster/clusters_cluster.tsv"):
                write(self.root / name, "")
            write(self.root / "preprocess/preprocess_summary.json",
                  json.dumps({"source_sha256": checksum, "counts": {}}))
            write(self.root / "split/split_summary.json", "old")
            write(self.root / "split/independent_verification.json", '{"status":"passed"}')
            argv = ["pfam", "--split-only", "--input", str(source), *shared]

            def build(_, __, staging, seed):
                write(staging / "split_summary.json", "new")
                return {"split_unique_counts": {}, "clusters": 0}

            with patch.object(sys, "argv", argv), patch.object(pfam, "split", build), \
                    patch.object(pfam, "verify", return_value={"status": "mock"}):
                yield

    def test_manifest_replace_failure_rolls_back_both_cli_paths(self):
        replace = output_store.os.replace

        def fail_manifest(src, dst):
            if Path(dst) == self.manifest:
                raise PermissionError("manifest is busy")
            replace(src, dst)

        for module in (gv, pfam):
            with self.subTest(module=module.__name__), self.partial_update(module):
                before = snapshot(self.base)
                with patch.object(output_store.os, "replace", fail_manifest):
                    with self.assertRaisesRegex(PermissionError, "manifest is busy"):
                        module.main()
                self.assertEqual(snapshot(self.base), before)
                self.assertFalse(list(self.base.rglob(".*.staging_*")))
                self.assertFalse((self.base / ".run.updating").exists())

    def test_success_updates_manifest_and_invalidates_old_reports(self):
        with self.partial_update(pfam), redirect_stdout(io.StringIO()):
            pfam.main()
        self.assertEqual((self.root / "split/split_summary.json").read_text(), "new")
        self.assertFalse((self.root / "split/independent_verification.json").exists())
        manifest = json.loads(self.manifest.read_bytes())
        self.assertEqual(manifest["cluster_parameters"], self.params)
        self.assertIn("split", manifest)
        with self.partial_update(gv), redirect_stdout(io.StringIO()):
            gv.main()
        self.assertEqual((self.root / "validation/validation_summary.json").read_text(), "new")
        self.assertIn("validation", json.loads(self.manifest.read_bytes()))
        self.assertFalse(self.report.exists())

    def test_interruption_after_manifest_rename_restores_previous_snapshot(self):
        publish = output_store.write_json_atomic

        def interrupt(path, value):
            publish(path, value)
            raise KeyboardInterrupt

        with self.partial_update(gv):
            before = snapshot(self.base)
            with patch.object(output_store, "write_json_atomic", interrupt):
                with self.assertRaises(KeyboardInterrupt):
                    gv.main()
            self.assertEqual(snapshot(self.base), before)

    def test_first_publication_failure_removes_uncommitted_output(self):
        self.manifest.unlink()
        target = self.root / "fresh"
        staging = self.root / "stage"
        write(staging / "record", "new")
        with output_store.output_lock(self.root) as backup:
            with self.assertRaises(TypeError):
                output_store.replace_directory(staging, target, backup, manifest={"bad": object()})
        self.assertFalse(target.exists())
        self.assertFalse(self.manifest.exists())
        self.assertEqual((staging / "record").read_text(), "new")

    def test_full_swap_recovers_from_directory_rename_error(self):
        before = snapshot(self.root)
        staging = self.base / "stage"
        write(staging / "manifest.json", "new")
        with output_store.output_lock(self.root) as backup:
            with patch.object(output_store.os, "replace", side_effect=PermissionError):
                with self.assertRaises(PermissionError):
                    output_store.replace_directory(staging, self.root, backup)
            self.assertEqual(snapshot(self.root), before)
            output_store.replace_directory(staging, self.root, backup)
        self.assertEqual(self.manifest.read_text(), "new")
        self.assertFalse(backup.exists())

    def test_custom_output_preserves_unrelated_file(self):
        note = self.base / "notes.json"
        write(note, '{"comment":"keep"}')
        with self.assertRaises(ValueError):
            output_store.retire_audit(self.root, note)
        self.assertEqual(note.read_text(), '{"comment":"keep"}')

    def test_reject_misleading_directory_names_and_nested_notes(self):
        checks = [
            ("manifest.json", gv.FULL_OWNED_TOP, gv.FULL_OWNED_SUB),
            ("validation/all_records.csv", gv.FULL_OWNED_TOP, gv.FULL_OWNED_SUB),
            ("manifest.json", pfam.FULL_OWNED_TOP, pfam.full_layout()),
            ("cluster/work", pfam.FULL_OWNED_TOP, pfam.full_layout()),
            ("metrics.json", evaluate.EVAL_OWNED_TOP, evaluate.EVAL_OWNED_SUB),
            ("hmm/summary.json", evaluate.EVAL_OWNED_TOP, evaluate.EVAL_OWNED_SUB),
        ]
        for index, (name, top, sub) in enumerate(checks):
            with self.subTest(name=name):
                target = self.base / str(index)
                note = target / name / "notes.txt"
                write(note, "keep")
                with self.assertRaises(ValueError):
                    output_store.validate_output_target(target, True, top, sub)
                self.assertEqual(note.read_text(), "keep")

    def test_failed_audit_retires_previous_success(self):
        for module, report in [(verify_gv, self.report),
                               (verify_pfam, self.root / "split/independent_verification.json")]:
            with self.subTest(module=module.__name__):
                write(report, '{"status":"passed","old":true}')
                argv = ["verify", "--run-dir", str(self.root)]
                with patch.object(sys, "argv", argv), patch.object(module, "verify_run", side_effect=ValueError):
                    with self.assertRaises(ValueError):
                        module.main()
                self.assertFalse(report.exists())
                with patch.object(sys, "argv", argv), patch.object(
                    module, "verify_run", side_effect=lambda _, p: output_store.write_json_atomic(p, {"status": "passed"})
                ):
                    module.main()
                self.assertEqual(json.loads(report.read_bytes()), {"status": "passed"})
        history = list((self.base / ".run.audit-history").glob("*.json"))
        self.assertEqual(len(history), 2)
        self.assertTrue(all(json.loads(p.read_bytes())["old"] for p in history))

    def test_busy_output_refuses_concurrent_updates_and_preserves_backups(self):
        with output_store.output_lock(self.root) as backup:
            with self.assertRaises(FileExistsError), output_store.output_lock(self.root):
                self.fail("second writer should not enter")
        self.assertFalse(backup.exists())
        with self.partial_update(gv):
            rename = Path.rename

            def fail_restore(path, target):
                if path == backup / "previous":
                    raise PermissionError("directory busy")
                return rename(path, target)

            with patch.object(Path, "rename", fail_restore), \
                    patch.object(output_store, "write_json_atomic", side_effect=OSError("disk error")):
                with self.assertRaisesRegex(OSError, "保留恢复目录"):
                    gv.main()
        with self.assertRaises(FileExistsError), output_store.output_lock(self.root):
            self.fail("interrupted backup should not be overwritten")
        self.assertEqual((backup / "previous/validation_summary.json").read_text(), "old")
        self.assertEqual(json.loads((backup / "manifest.json").read_bytes())["cluster_parameters"], self.params)
        self.assertEqual(json.loads((backup / "independent_verification.json").read_bytes())["status"], "passed")


if __name__ == "__main__":
    unittest.main()
