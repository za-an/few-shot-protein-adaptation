"""Filesystem safeguards shared by the command-line tools."""

from __future__ import annotations

from contextlib import contextmanager
import json
import os
from pathlib import Path
import shutil
import stat
import tempfile
from typing import Iterator
from uuid import uuid4


def write_json_atomic(path: Path, value: object) -> None:
    text = json.dumps(value, ensure_ascii=False, indent=2) + "\n"
    fd, name = tempfile.mkstemp(prefix=f".{path.name}.tmp_", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(name, path)
    except BaseException:
        Path(name).unlink(missing_ok=True)
        raise


def _kind(path: Path) -> int | None:
    """Check the entry itself, including dangling links and Windows junctions."""
    try:
        info = path.lstat()
    except FileNotFoundError:
        return None
    reparse = os.name == "nt" and info.st_file_attributes & stat.FILE_ATTRIBUTE_REPARSE_POINT
    if stat.S_ISLNK(info.st_mode) or reparse:
        raise ValueError(f"拒绝覆盖链接或重解析点：{path}")
    return stat.S_IFMT(info.st_mode)


def check_owned_entries(
    path: Path, owned_top: frozenset[str], owned_sub: dict[str, frozenset[str]] | None = None,
) -> None:
    for entry in path.iterdir():
        if entry.name not in owned_top:
            raise ValueError(f"输出目录包含非本任务产出文件，拒绝覆盖：{entry}")
        kind = _kind(entry)
        if owned_sub and entry.name in owned_sub:
            if kind != stat.S_IFDIR:
                raise ValueError(f"预期为目录，拒绝覆盖：{entry}")
            check_owned_entries(entry, owned_sub[entry.name])
        elif entry.name == "work":
            # Scratch contents have no stable file list. Never remove unrecognised files.
            if kind != stat.S_IFDIR or any(entry.iterdir()):
                raise ValueError(f"临时目录类型异常或仍有文件，请先检查并保留：{entry}")
        elif kind != stat.S_IFREG:
            raise ValueError(f"预期为普通文件，拒绝覆盖：{entry}")


def validate_output_target(
    path: Path, force: bool, owned_top: frozenset[str], owned_sub: dict[str, frozenset[str]] | None = None,
) -> None:
    kind = _kind(path)
    if kind is None:
        return
    if kind != stat.S_IFDIR or not path.name or path.name == "..":
        raise ValueError(f"请指定独立的输出目录：{path}")
    if Path.cwd().resolve().is_relative_to(path.resolve()):
        raise ValueError(f"请指定独立的输出目录：{path}")
    if any(path.iterdir()):
        if not force:
            raise FileExistsError(f"输出目录非空：{path}")
        check_owned_entries(path, owned_top, owned_sub)


@contextmanager
def output_lock(root: Path) -> Iterator[Path]:
    """Serialize updates and audits. Leave interrupted backups for manual recovery."""
    if not root.name or root.name == ".." or _kind(root) not in (None, stat.S_IFDIR):
        raise ValueError(f"请指定独立的输出目录：{root}")
    backup = root.parent / f".{root.name}.updating"
    try:
        backup.mkdir(parents=True)
    except FileExistsError as exc:
        raise FileExistsError(f"输出正在使用或上次更新被中断，请检查恢复目录：{backup}") from exc
    try:
        yield backup
    finally:
        # A failed rollback must never cause the only surviving copy to be cleaned up.
        if any(backup.iterdir()):
            raise OSError(f"更新未清理完毕。为保护现有文件，已保留恢复目录：{backup}")
        backup.rmdir()


def replace_directory(
    staging: Path, target: Path, backup: Path, *, manifest: dict | None = None,
    audit: Path | None = None,
) -> None:
    """Commit a directory and, for partial rebuilds, its parent manifest together."""
    if _kind(staging) != stat.S_IFDIR or staging.parent.resolve() != target.parent.resolve():
        raise ValueError(f"需要目标路径旁的临时目录：{staging}")
    if staging.resolve() == target.resolve():
        raise ValueError("临时目录和输出目录必须不同")
    previous = backup / "previous"
    manifest_path = target.parent / "manifest.json"
    metadata = [audit] if audit is not None else []
    if manifest is not None:
        metadata.append(manifest_path)
    for path in metadata:
        if _kind(path) not in (None, stat.S_IFREG):
            raise ValueError(f"预期为普通文件，拒绝覆盖：{path}")
    try:
        for path in metadata:
            if path.exists():
                path.rename(backup / path.name)
        if target.exists():
            target.rename(previous)
        os.replace(staging, target)
        if manifest is not None:
            try:
                write_json_atomic(manifest_path, manifest)
            except BaseException:
                # An interruption can arrive just after the final rename.
                manifest_path.unlink(missing_ok=True)
                raise
    except BaseException:
        if not staging.exists() and target.exists():
            target.rename(staging)
        if previous.exists():
            previous.rename(target)
        for path in reversed(metadata):
            saved = backup / path.name
            if saved.exists():
                saved.rename(path)
        raise
    if previous.exists():
        shutil.rmtree(previous)
    for path in metadata:
        (backup / path.name).unlink(missing_ok=True)


def retire_audit(root: Path, output: Path) -> None:
    """Only a successful new audit may occupy the current report path."""
    kind = _kind(output)
    if kind is None:
        return
    if kind != stat.S_IFREG:
        raise ValueError(f"审计报告路径不是普通文件：{output}")
    # Do not move arbitrary input files supplied as a custom report path.
    data = json.loads(output.read_text(encoding="utf-8-sig"))
    if not isinstance(data, dict) or data.get("status") != "passed":
        raise ValueError(f"无法确认旧审计报告的来源，请检查：{output}")
    history = root.parent / f".{root.name}.audit-history"
    if _kind(history) not in (None, stat.S_IFDIR):
        raise ValueError(f"审计历史路径不是目录：{history}")
    history.mkdir(exist_ok=True)
    output.rename(history / f"{uuid4().hex}-{output.name}")
