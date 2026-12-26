"""PF00512 的 Stockholm 预处理、MMseqs2 聚类和按簇固定划分。

只使用 Python 标准库。所有输出写入 --output-dir；已有非空目录默认拒绝覆盖。
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Iterable

AA20 = frozenset("ACDEFGHIKLMNPQRSTVWY")
SPLITS = ("train", "validation", "test")
SIZES = (100, 1000, 10000)
ID_PATTERN = re.compile(r"^[^\s/]+/[1-9][0-9]*-[1-9][0-9]*$")
VERSION = "1.0.0"

PREPROCESS_OWNED = frozenset({"records.tsv", "unique.fasta", "preprocess_summary.json"})
CLUSTER_OWNED = frozenset({"command.json", "mmseqs.log", "clusters_cluster.tsv", "clusters_rep_seq.fasta", "clusters_all_seqs.fasta", "work"})
FULL_OWNED_TOP = frozenset({"manifest.json", "preprocess", "cluster", "split"})


def require(condition: bool, message: str = "校验失败") -> None:
    if not condition:
        raise ValueError(message)


def split_owned_names() -> frozenset[str]:
    return frozenset({
        "clusters.tsv", "unique_splits.tsv", "all_records.tsv",
        "train.fasta", "validation.fasta", "test.fasta", "train_all.fasta",
        "split_summary.json", "verification.json", "independent_verification.json",
        *(f"train_{size}.fasta" for size in SIZES),
    })


def write_json_atomic(path: Path, value: object) -> None:
    text = json.dumps(value, ensure_ascii=False, indent=2) + "\n"
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.tmp_", dir=path.parent)
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(text)
        os.replace(tmp_path, path)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def write_tsv(path: Path, fields: list[str], rows: Iterable[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        header = handle.readline()
        handle.seek(0)
        delimiter = "\t" if "\t" in header else ","
        return list(csv.DictReader(handle, delimiter=delimiter))


# 向后兼容别名
write_csv = write_tsv
read_csv = read_tsv


def fasta(path: Path, records: Iterable[tuple[str, str]]) -> int:
    count = 0
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n{sequence}\n")
            count += 1
    return count


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    if name in records:
                        raise ValueError(f"FASTA 重复 ID：{name}")
                    records[name] = "".join(chunks)
                name = line[1:].split()[0]
                if not name:
                    raise ValueError(f"FASTA 第 {line_number} 行 ID 为空")
                chunks = []
            elif line:
                if name is None:
                    raise ValueError(f"FASTA 第 {line_number} 行有序列但无标题")
                chunks.append(line)
    if name is not None:
        if name in records:
            raise ValueError(f"FASTA 重复 ID：{name}")
        records[name] = "".join(chunks)
    return records


def preprocess(source: Path, output: Path) -> dict:
    """解析全部序列行；异常记录保留在 TSV，但不进入唯一序列 FASTA。"""
    output.mkdir(parents=True)
    raw_path = output / "records.tsv"
    unique_path = output / "unique.fasta"
    counts = Counter()
    lengths = Counter()
    chars = Counter()
    representatives: dict[str, str] = {}
    aligned_length: int | None = None
    expected: int | None = None
    seen: set[str] = set()
    ended = False

    with source.open(encoding="ascii") as src, raw_path.open("w", encoding="utf-8", newline="") as raw:
        fields = ["input_order", "record_id", "representative_id", "sequence", "length", "status", "reason"]
        writer = csv.DictWriter(raw, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for line_number, line in enumerate(src, 1):
            if line.startswith("#=GF SQ"):
                expected = int(line.split()[2])
            if line.startswith("//"):
                ended = True
                continue
            if ended and line.strip():
                raise ValueError(f"第 {line_number} 行位于 Stockholm 结束标记之后")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != 2:
                raise ValueError(f"第 {line_number} 行不是两列序列记录：{line[:120]!r}")
            name, aligned = parts
            if name in seen:
                raise ValueError(f"第 {line_number} 行记录 ID 重复：{name}")
            seen.add(name)
            if not ID_PATTERN.fullmatch(name):
                raise ValueError(f"第 {line_number} 行 ID 不符合 Pfam accession/start-end：{name}")
            start, end = map(int, name.rsplit("/", 1)[1].split("-"))
            if end < start:
                raise ValueError(f"第 {line_number} 行坐标倒置：{name}")
            if aligned_length is None:
                aligned_length = len(aligned)
            if len(aligned) != aligned_length:
                raise ValueError(f"第 {line_number} 行比对长度不一致：{name}")
            if any(c not in ".-" and not c.isalpha() for c in aligned):
                raise ValueError(f"第 {line_number} 行含非法比对字符：{name}")
            sequence = aligned.replace(".", "").replace("-", "").upper()
            chars.update(sequence)
            lengths[len(sequence)] += 1
            counts["raw_records"] += 1
            reasons = []
            if not sequence:
                reasons.append("empty_after_ungap")
            ambiguous = sorted(set(sequence) - AA20)
            if ambiguous:
                reasons.append("ambiguous:" + "".join(ambiguous))
            if reasons:
                status, representative = "excluded", ""
                counts["excluded_records"] += 1
                for reason in reasons:
                    counts[reason.split(":", 1)[0] + "_records"] += 1
            else:
                counts["valid_records"] += 1
                representative = representatives.get(sequence, "")
                if representative:
                    status = "duplicate"
                    counts["duplicate_records"] += 1
                else:
                    representative = name
                    representatives[sequence] = name
                    status = "unique"
                    counts["unique_sequences"] += 1
            writer.writerow({
                "input_order": counts["raw_records"], "record_id": name,
                "representative_id": representative, "sequence": sequence,
                "length": len(sequence), "status": status, "reason": ";".join(reasons),
            })
            if counts["raw_records"] % 100000 == 0:
                print(f"预处理 {counts['raw_records']} 条", flush=True)
    if not ended or expected is None or counts["raw_records"] != expected:
        raise ValueError(f"Stockholm 完整性不符：SQ={expected}，解析={counts['raw_records']}，结束标记={ended}")
    require(counts["valid_records"] == counts["unique_sequences"] + counts["duplicate_records"], "有效记录勾稽失败")
    require(counts["raw_records"] == counts["valid_records"] + counts["excluded_records"], "原始记录勾稽失败")
    fasta(unique_path, ((name, seq) for seq, name in representatives.items()))
    summary = {
        "schema_version": VERSION, "source": str(source), "source_sha256": sha256(source),
        "counts": dict(counts), "aligned_columns": aligned_length,
        "sequence_length_min": min(lengths) if lengths else 0,
        "sequence_length_max": max(lengths) if lengths else 0,
        "character_counts": dict(sorted(chars.items())),
        "cleaning": "删除 Stockholm 插入列 '.' 和 gap '-'，字母转大写；空序列或含非 AA20 字符的记录排除出聚类；完全重复继承首次出现的代表。",
    }
    write_json(output / "preprocess_summary.json", summary)
    return summary


def cluster(preprocess_dir: Path, output: Path, args: argparse.Namespace) -> None:
    output.mkdir(parents=True)
    command = [
        args.mmseqs, "easy-cluster", str(preprocess_dir / "unique.fasta"),
        str(output / "clusters"), str(output / "work"),
        "--min-seq-id", str(args.min_seq_id), "-c", str(args.coverage),
        "--cov-mode", str(args.cov_mode), "--cluster-mode", str(args.cluster_mode),
        "--single-step-clustering", "1", "--threads", str(args.threads),
    ]
    (output / "command.json").write_text(json.dumps(command, ensure_ascii=False, indent=2) + "\n")
    with (output / "mmseqs.log").open("w", encoding="utf-8") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    if not (output / "clusters_cluster.tsv").is_file():
        raise RuntimeError("MMseqs2 未生成 clusters_cluster.tsv")


def allocate_clusters(sizes: list[int], seed: int) -> dict[int, str]:
    """固定随机簇顺序，以训练簇数比例近似 80/10/10；序列数比例由实际簇大小决定。"""
    n = len(sizes)
    if n < 3:
        raise ValueError("至少需要 3 个簇才能划分")
    validation_n = max(1, math.floor(n * 0.1))
    test_n = max(1, math.floor(n * 0.1))
    train_n = n - validation_n - test_n
    if train_n < 1:
        raise ValueError("训练簇为空")
    order = list(range(n))
    random.Random(seed).shuffle(order)
    assignment = {}
    for index, cluster_id in enumerate(order):
        assignment[cluster_id] = "train" if index < train_n else "validation" if index < train_n + validation_n else "test"
    return assignment


def split(preprocess_dir: Path, cluster_dir: Path, output: Path, seed: int) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    raw = read_csv(preprocess_dir / "records.tsv")
    unique = read_fasta(preprocess_dir / "unique.fasta")
    pairs = []
    with (cluster_dir / "clusters_cluster.tsv").open(encoding="utf-8", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if len(row) != 2 or not all(row):
                raise ValueError(f"聚类 TSV 第 {line_number} 行格式错误")
            pairs.append(row)
    members = [name for _, name in pairs]
    if len(members) != len(set(members)) or set(members) != set(unique):
        raise ValueError("聚类成员与唯一序列不是一一对应")
    cluster_names = sorted({rep for rep, _ in pairs})
    cluster_ids = {name: i for i, name in enumerate(cluster_names)}
    rep_to_id = {rep: cluster_ids[rep] for rep, _ in pairs}
    member_cluster = {member: rep_to_id[rep] for rep, member in pairs}
    if any(member_cluster[rep] != rep_to_id[rep] for rep in cluster_names):
        raise ValueError("聚类代表与成员簇不一致")
    sizes = [0] * len(cluster_names)
    for cluster_id in member_cluster.values():
        sizes[cluster_id] += 1
    assignment = allocate_clusters(sizes, seed)
    rng = random.Random(seed + 1)
    train_ids = sorted(name for name, cid in member_cluster.items() if assignment[cid] == "train")
    rng.shuffle(train_ids)
    if len(train_ids) < max(SIZES):
        raise ValueError(f"训练唯一序列只有 {len(train_ids)}，不足 {max(SIZES)}")
    subsets = {size: sorted(train_ids[:size]) for size in SIZES}
    subset_sets = {size: set(names) for size, names in subsets.items()}
    subset_lookup = {name: ";".join(str(size) for size in SIZES if name in subset_sets[size]) for name in train_ids}

    cluster_rows = []
    for rep in cluster_names:
        cid = rep_to_id[rep]
        cluster_rows.append({"cluster_id": cid, "representative_id": rep, "unique_size": sizes[cid], "split": assignment[cid]})
    write_csv(output / "clusters.tsv", ["cluster_id", "representative_id", "unique_size", "split"], cluster_rows)
    split_rows = []
    for name in sorted(unique):
        cid = member_cluster[name]
        split_rows.append({"record_id": name, "cluster_id": cid, "split": assignment[cid], "train_subset_size": subset_lookup.get(name, "")})
    write_csv(output / "unique_splits.tsv", ["record_id", "cluster_id", "split", "train_subset_size"], split_rows)
    all_rows = []
    for row in raw:
        if row["status"] == "excluded":
            all_rows.append({**row, "cluster_id": "", "split": "excluded", "train_subset_size": ""})
        else:
            rep = row["representative_id"]
            cid = member_cluster[rep]
            all_rows.append({**row, "cluster_id": cid, "split": assignment[cid], "train_subset_size": subset_lookup.get(rep, "")})
    fields = ["input_order", "record_id", "representative_id", "sequence", "length", "status", "reason", "cluster_id", "split", "train_subset_size"]
    write_csv(output / "all_records.tsv", fields, all_rows)
    for split_name in SPLITS:
        fasta(output / f"{split_name}.fasta", ((name, unique[name]) for name in sorted(unique) if assignment[member_cluster[name]] == split_name))
    fasta(output / "train_all.fasta", ((name, unique[name]) for name in sorted(train_ids)))
    for size, names in subsets.items():
        fasta(output / f"train_{size}.fasta", ((name, unique[name]) for name in names))
    summary = {
        "schema_version": VERSION, "seed": seed,
        "split_method": "对簇 ID 排序后以 seed 随机打乱；按簇数 floor(10%) 分给 validation 和 test，其余为 train；序列数比例由簇大小决定。",
        "subsample_method": "train 内按 record_id 排序后以 seed+1 随机打乱，依次截取前缀；输出 ID 排序，100 ⊂ 1000 ⊂ 10000 ⊂ train_all；train_subset_size 记录所属全部子集，以分号分隔。",
        "unique_sequences": len(unique), "clusters": len(cluster_names),
        "split_unique_counts": {s: sum(assignment[cid] == s for cid in member_cluster.values()) for s in SPLITS},
        "split_cluster_counts": {s: sum(v == s for v in assignment.values()) for s in SPLITS},
        "train_subset_counts": {str(size): len(names) for size, names in subsets.items()},
        "excluded_raw_records": sum(row["status"] == "excluded" for row in raw),
        "input_sha256": {name: sha256(path) for name, path in [("records.tsv", preprocess_dir / "records.tsv"), ("unique.fasta", preprocess_dir / "unique.fasta"), ("clusters_cluster.tsv", cluster_dir / "clusters_cluster.tsv")]},
    }
    write_json(output / "split_summary.json", summary)
    return summary


def verify(preprocess_dir: Path, cluster_dir: Path, split_dir: Path) -> dict:
    raw = read_csv(preprocess_dir / "records.tsv")
    unique = read_fasta(preprocess_dir / "unique.fasta")
    rows = read_csv(split_dir / "unique_splits.tsv")
    all_rows = read_csv(split_dir / "all_records.tsv")
    clusters = read_csv(split_dir / "clusters.tsv")
    require(len(raw) == len(all_rows), "原始记录数与 all_records.tsv 不一致")
    require(len(rows) == len(unique), "唯一序列数与 unique_splits.tsv 不一致")
    require({r["record_id"] for r in rows} == set(unique), "unique_splits.tsv 记录 ID 与唯一序列不一致")
    require(len({r["record_id"] for r in rows}) == len(rows), "unique_splits.tsv 存在重复 ID")
    require(len({r["cluster_id"] for r in rows}) == len(clusters), "聚类簇数与 clusters.tsv 不一致")
    cluster_split = {r["cluster_id"]: r["split"] for r in clusters}
    require(all(cluster_split[r["cluster_id"]] == r["split"] for r in rows), "存在跨集合泄漏的聚类簇")
    require(len({r["split"] for r in clusters}) == 3, "三分集未覆盖全部三个集合")
    for split_name in SPLITS:
        records = read_fasta(split_dir / f"{split_name}.fasta")
        expected = {r["record_id"] for r in rows if r["split"] == split_name}
        require(set(records) == expected, f"{split_name}.fasta 记录集合与清单不一致")
        require(all(records[name] == unique[name] for name in records), f"{split_name}.fasta 序列内容与预处理不一致")
    train_all = read_fasta(split_dir / "train_all.fasta")
    require(set(train_all) == {r["record_id"] for r in rows if r["split"] == "train"}, "train_all.fasta 与 train 清单不一致")
    previous = set()
    for size in SIZES:
        current = read_fasta(split_dir / f"train_{size}.fasta")
        require(len(current) == size, f"train_{size}.fasta 规模不符")
        require(previous < set(current) <= set(train_all), f"train_{size}.fasta 嵌套关系不成立")
        require(all(current[name] == unique[name] for name in current), f"train_{size}.fasta 序列内容与预处理不一致")
        previous = set(current)
    row_by_id = {r["record_id"]: r for r in rows}
    for old, new in zip(raw, all_rows):
        require(old["record_id"] == new["record_id"] and old["sequence"] == new["sequence"], "all_records.tsv 与预处理记录顺序或内容不符")
        if old["status"] == "excluded":
            require(new["split"] == "excluded" and not new["cluster_id"], "排除记录归属标记错误")
        else:
            expected = row_by_id[old["representative_id"]]
            require(new["cluster_id"] == expected["cluster_id"] and new["split"] == expected["split"], "重复记录继承代表簇/划分失败")
            require(new["train_subset_size"] == expected["train_subset_size"], "重复记录继承子集标签失败")
    require(len({r["sequence"] for r in raw if r["status"] != "excluded"}) == len(unique), "去重后唯一序列数勾稽失败")
    summary = read_json(split_dir / "split_summary.json")
    checks = {
        "status": "passed", "raw_records_accounted": len(all_rows),
        "unique_sequences": len(unique), "clusters": len(clusters),
        "cluster_split_isolation": True, "nested_subsets": True,
        "sequence_content_matches_preprocess": True,
        "duplicate_inheritance_verified": True,
        "excluded_records_retained": sum(r["split"] == "excluded" for r in all_rows),
        "split_unique_counts": summary["split_unique_counts"],
        "split_cluster_counts": summary["split_cluster_counts"],
        "scope": "验证 MMseqs2 输出的簇不跨集合；不声称任意跨集合序列对的相似度均低于阈值。",
    }
    write_json(split_dir / "verification.json", checks)
    return checks


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def check_owned_entries(path: Path, owned_top: frozenset[str], owned_sub: dict[str, frozenset[str]] | None = None) -> None:
    for entry in path.iterdir():
        if entry.name not in owned_top:
            raise ValueError(f"输出目录包含非本任务产出文件，拒绝覆盖：{entry}")
        if owned_sub and entry.name in owned_sub:
            if not entry.is_dir():
                raise ValueError(f"输出目录中预期子目录为普通文件，拒绝覆盖：{entry}")
            allowed = owned_sub[entry.name]
            for child in entry.iterdir():
                if child.name not in allowed:
                    raise ValueError(f"子目录包含非本任务产出文件，拒绝覆盖：{child}")


def validate_output_target(path: Path, force: bool, owned_top: frozenset[str], owned_sub: dict[str, frozenset[str]] | None = None) -> None:
    if path.exists():
        if path.is_symlink() or path == Path(path.anchor):
            raise ValueError("拒绝覆盖符号链接或文件系统根目录")
        if not path.is_dir():
            raise ValueError(f"输出路径已存在且不是目录：{path}")
        if any(path.iterdir()):
            if not force:
                raise FileExistsError(f"输出目录非空，使用新目录或显式 --force：{path}")
            check_owned_entries(path, owned_top, owned_sub)


def prepare_output(path: Path, force: bool, owned_top: frozenset[str] | None = None, owned_sub: dict[str, frozenset[str]] | None = None) -> None:
    """兼容旧调用：先校验非空与文件归属，不破坏包含无关文件的目录。"""
    allowed = owned_top if owned_top is not None else FULL_OWNED_TOP
    validate_output_target(path, force, allowed, owned_sub)
    if path.exists() and any(path.iterdir()):
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)


def atomic_replace_dir(staging: Path, target: Path, force: bool, owned_top: frozenset[str], owned_sub: dict[str, frozenset[str]] | None = None) -> None:
    validate_output_target(target, force, owned_top, owned_sub)
    backup: Path | None = None
    if target.exists():
        backup = Path(tempfile.mkdtemp(prefix=f".{target.name}.backup_", dir=target.parent))
        backup.rmdir()
        os.replace(target, backup)
    try:
        os.replace(staging, target)
    except BaseException:
        if backup is not None and backup.exists() and not target.exists():
            os.replace(backup, target)
        raise
    if backup is not None and backup.exists():
        shutil.rmtree(backup)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/pfam/PF00512.full.sto"))
    parser.add_argument("--output-dir", type=Path, default=Path("data/work/pf00512_v1"))
    parser.add_argument("--min-seq-id", type=float, default=0.5)
    parser.add_argument("--coverage", type=float, default=0.8)
    parser.add_argument("--cov-mode", type=int, default=0)
    parser.add_argument("--cluster-mode", type=int, default=0)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--mmseqs", default="mmseqs")
    parser.add_argument("--split-only", action="store_true", help="复用已完成的 preprocess/cluster，仅重建 split；用于不改变聚类的划分修订")
    parser.add_argument("--force", action="store_true", help="仅在验证目录全为本任务产物后，于重建成功时原子替换")
    args = parser.parse_args()
    if not 0 <= args.min_seq_id <= 1 or not 0 <= args.coverage <= 1:
        parser.error("相似度与覆盖度必须在 [0,1]")
    if args.threads < 1:
        parser.error("threads 必须大于 0")
    if not args.input.is_file():
        parser.error(f"输入 Stockholm 文件不存在：{args.input}")

    split_owned = split_owned_names()
    full_owned_sub = {"preprocess": PREPROCESS_OWNED, "cluster": CLUSTER_OWNED, "split": split_owned}

    if args.split_only:
        pre_dir = args.output_dir / "preprocess"
        cluster_dir = args.output_dir / "cluster"
        split_target = args.output_dir / "split"
        if not (pre_dir / "unique.fasta").is_file() or not (pre_dir / "records.tsv").is_file() or not (pre_dir / "preprocess_summary.json").is_file() or not (cluster_dir / "clusters_cluster.tsv").is_file():
            parser.error("--split-only 需要已完成的 preprocess（unique.fasta/records.tsv/preprocess_summary.json）和 cluster/clusters_cluster.tsv")
        preprocess_summary = read_json(pre_dir / "preprocess_summary.json")
        if preprocess_summary.get("source_sha256") != sha256(args.input):
            parser.error("当前输入与已完成预处理的 SHA-256 不一致")
        if "counts" not in preprocess_summary:
            parser.error("preprocess_summary.json 缺少 counts 字段")
        validate_output_target(split_target, args.force, split_owned)
        staging = Path(tempfile.mkdtemp(prefix=".split.staging_", dir=args.output_dir))
        try:
            split_summary = split(pre_dir, cluster_dir, staging, args.seed)
            checks = verify(pre_dir, cluster_dir, staging)
            atomic_replace_dir(staging, split_target, args.force, split_owned)
        except BaseException:
            shutil.rmtree(staging, ignore_errors=True)
            raise
        manifest = {
            "schema_version": VERSION, "preprocess": preprocess_summary["counts"],
            "cluster_parameters": {key: getattr(args, key) for key in ("min_seq_id", "coverage", "cov_mode", "cluster_mode", "threads")},
            "split": split_summary, "verification": checks,
        }
        write_json_atomic(args.output_dir / "manifest.json", manifest)
    else:
        validate_output_target(args.output_dir, args.force, FULL_OWNED_TOP, full_owned_sub)
        args.output_dir.parent.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(prefix=f".{args.output_dir.name}.staging_", dir=args.output_dir.parent))
        try:
            preprocess_summary = preprocess(args.input, staging / "preprocess")
            cluster(staging / "preprocess", staging / "cluster", args)
            split_summary = split(staging / "preprocess", staging / "cluster", staging / "split", args.seed)
            checks = verify(staging / "preprocess", staging / "cluster", staging / "split")
            manifest = {
                "schema_version": VERSION, "preprocess": preprocess_summary["counts"],
                "cluster_parameters": {key: getattr(args, key) for key in ("min_seq_id", "coverage", "cov_mode", "cluster_mode", "threads")},
                "split": split_summary, "verification": checks,
            }
            write_json(staging / "manifest.json", manifest)
            atomic_replace_dir(staging, args.output_dir, args.force, FULL_OWNED_TOP, full_owned_sub)
        except BaseException:
            shutil.rmtree(staging, ignore_errors=True)
            raise
    print(json.dumps({"counts": preprocess_summary["counts"], "split": split_summary["split_unique_counts"], "clusters": split_summary["clusters"], "verification": checks["status"]}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, AssertionError, subprocess.CalledProcessError) as exc:
        sys.exit(f"流程失败：{exc}")
