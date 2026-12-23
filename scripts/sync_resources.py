"""Download the public resources for G02-GVD01 using only the Python standard library."""

import argparse
import hashlib
import http.client
import json
from pathlib import Path
import sys
import time
import urllib.request
import zipfile


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = json.loads(Path(__file__).with_name("resources-v1.json").read_text("utf-8"))
BASE = "https://github.com/za-an/few-shot-protein-adaptation/releases/download/"
CACHE = ROOT / ".cache" / MANIFEST["release"]
BLOCK = 1024 * 1024


def transfer(source, dest=None, limit=None):
    """Hash a stream, optionally copying it, without loading a whole part into RAM."""
    digest = hashlib.sha256()
    count = 0
    while limit is None or count < limit:
        chunk = source.read(BLOCK if limit is None else min(BLOCK, limit - count))
        if not chunk:
            break
        count += len(chunk)
        digest.update(chunk)
        if dest is not None:
            dest.write(chunk)
    return count, digest.hexdigest()


def fetch_part(archive, part, offline):
    name, size, sha = part["name"], part["size"], part["sha256"]
    offset = archive.tell()
    # Resume only at a verified part boundary, even if the last run was interrupted.
    if transfer(archive, limit=size) == (size, sha):
        print(f"  {name} 已缓存")
        return
    attempts = 1 if offline else 4
    for attempt in range(attempts):
        archive.seek(offset)
        archive.truncate()
        print(f"  {name} ({size / 2**20:.1f} MiB)", flush=True)
        try:
            if offline:
                source = (offline / name).open("rb")
            else:
                url = BASE + MANIFEST["release"] + "/" + name
                source = urllib.request.urlopen(url, timeout=90)
            with source:
                if transfer(source, archive, size + 1) != (size, sha):
                    raise OSError(f"{name} 长度或 SHA-256 不符")
            return
        except (OSError, http.client.HTTPException) as error:
            if attempt + 1 == attempts:
                raise
            print(f"  {error}，稍后重试", flush=True)
            time.sleep(2 ** (attempt + 1))


def install(zf, name, sha):
    target = ROOT / name
    target.parent.mkdir(parents=True, exist_ok=True)
    # Open exclusively so an existing teammate's file can never be replaced.
    with zf.open(name) as source:
        out = target.open("xb")
        try:
            with out:
                if transfer(source, out)[1] != sha:
                    raise ValueError(f"解压校验失败：{name}")
        except BaseException:
            target.unlink(missing_ok=True)
            raise


def sync(key, args):
    group = MANIFEST["groups"][key]
    expected = {**group["files"], **group["extras"]}
    missing = {}
    for name, sha in expected.items():
        path = ROOT / name
        if not path.resolve().is_relative_to(ROOT) or path.is_symlink():
            raise ValueError(f"请检查文件路径：{name}")
        if not path.exists():
            missing[name] = sha
            continue
        with path.open("rb") as src:
            if transfer(src)[1] != sha:
                raise ValueError(f"已有文件版本不同，已保留原件。请先备份并移走：{name}")

    # Original upstream downloads may predate the additional release notices.
    absent = set(missing).intersection(group["files"])
    if not absent:
        print(f"{key} 原始文件均已通过校验，跳过下载")
        return
    if args.verify:
        raise ValueError(f"{key} 缺少 {len(absent)} 个文件，例如 {min(absent)}")
    print(f"{key} 正在同步")
    CACHE.mkdir(parents=True, exist_ok=True)
    archive = CACHE / (key + ".zip.partial")
    if archive.is_symlink() or not archive.resolve().is_relative_to(ROOT):
        raise ValueError("请检查缓存目录")
    with archive.open("r+b" if archive.exists() else "x+b") as stream:
        for part in group["parts"]:
            fetch_part(stream, part, args.from_dir)
        stream.truncate()
        with zipfile.ZipFile(stream) as zf:
            if sorted(zf.namelist()) != sorted(expected):
                raise ValueError(f"{key} 压缩包内容与清单不符")
            for name, sha in missing.items():
                install(zf, name, sha)
    archive.unlink()
    print(f"{key} 同步成功，已校验 {len(group['files'])} 个原始文件")


def main():
    parser = argparse.ArgumentParser(description="同步公开资源，保留已有文件。")
    groups = MANIFEST["groups"]
    parser.add_argument("--only", nargs="+", choices=groups, help="仅同步指定资源")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true", help="只校验原始文件，不联网")
    mode.add_argument("--from-dir", type=Path, help="从已下载的 Release 附件目录离线安装")
    args = parser.parse_args()
    for key in args.only or groups:
        sync(key, args)


if __name__ == "__main__":
    try:
        main()
    except (OSError, http.client.HTTPException, ValueError, zipfile.BadZipFile) as exc:
        sys.exit(f"同步未完成：{exc}")
    except KeyboardInterrupt:
        sys.exit("同步已暂停，重新运行可继续。")
