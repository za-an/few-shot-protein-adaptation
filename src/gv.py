"""GV design/data 全量校验、GvpA MMseqs2 聚类及按簇固定划分。"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile

AA20 = frozenset("ACDEFGHIKLMNPQRSTVWY")
SPLITS = ("train", "validation", "test")
VERSION = "1.0.0"

VALIDATION_OWNED = frozenset({
    "file_summary.csv", "a3m_summary.csv", "all_records.csv",
    "cross_family_duplicates.csv", "gvpa_cross_family_duplicates.csv",
    "validation_summary.json",
})
GVPA_SPLIT_OWNED = frozenset({
    "clusters.csv", "clusters_all_seqs.fasta", "clusters_cluster.tsv",
    "clusters_rep_seq.fasta", "command.json", "input.fasta", "mmseqs.log",
    "split_summary.json", "test.fasta", "train.fasta", "unique_splits.csv",
    "validation.fasta", "work",
})
FULL_OWNED_TOP = frozenset({"manifest.json", "validation", "gvpa_split", "independent_verification.json"})
FULL_OWNED_SUB = {"validation": VALIDATION_OWNED, "gvpa_split": GVPA_SPLIT_OWNED}


def require(condition: bool, message: str = "校验失败") -> None:
    if not condition:
        raise ValueError(message)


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


def read_fasta(path: Path) -> list[dict]:
    records = []
    record = None
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                record = {"input_order": len(records) + 1, "header": line[1:], "sequence_parts": [], "line": line_number}
                records.append(record)
            elif line.strip():
                if record is None:
                    raise ValueError(f"{path}:{line_number} 有序列但无标题")
                record["sequence_parts"].append("".join(line.split()).upper())
    for record in records:
        record["sequence"] = "".join(record.pop("sequence_parts"))
        record["record_id"] = record["header"].split()[0] if record["header"].strip() else ""
    return records


def write_fasta(path: Path, records: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            handle.write(f">{record['record_id']}\n{record['sequence']}\n")


def write_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def validate_gv(input_dir: Path, output: Path) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    fastas = sorted(input_dir.glob("*.fasta"))
    a3ms = sorted(input_dir.glob("*.a3m"))
    if len(fastas) != 16 or len(a3ms) != 15:
        raise ValueError(f"预期 16 FASTA/15 A3M，实际 {len(fastas)}/{len(a3ms)}")
    natural = (input_dir / "natural_gvp.fasta").read_bytes()
    gvpa = (input_dir / "GvpA.fasta").read_bytes()
    require(natural == gvpa, "natural_gvp.fasta 不再是 GvpA 的原样别名，拒绝静默排除")
    records = []
    summary = []
    totals = Counter()
    for path in fastas:
        if path.name == "natural_gvp.fasta":
            continue
        family = path.stem
        seen_ids = set()
        seen_sequences = set()
        counts = Counter()
        for record in read_fasta(path):
            record["family"] = family
            record["source_file"] = path.name
            counts["records"] += 1
            if not record["record_id"]:
                counts["empty_header"] += 1
            elif record["record_id"] in seen_ids:
                counts["duplicate_record_ids"] += 1
            seen_ids.add(record["record_id"])
            if not record["sequence"]:
                counts["empty_sequence"] += 1
            if record["sequence"] in seen_sequences:
                counts["within_file_duplicate_records"] += 1
            seen_sequences.add(record["sequence"])
            ambiguous = sorted(set(record["sequence"]) - AA20)
            if ambiguous:
                counts["ambiguous_records"] += 1
                for char in ambiguous:
                    counts[f"char_{char}"] += record["sequence"].count(char)
            record["ambiguous_characters"] = "".join(ambiguous)
            record["length"] = len(record["sequence"])
            records.append(record)
        counts["unique_sequences"] = len(seen_sequences)
        for zero_field in ("empty_header", "empty_sequence", "duplicate_record_ids", "within_file_duplicate_records", "ambiguous_records", "char_X", "char_B"):
            counts.setdefault(zero_field, 0)
        summary.append({"family": family, "file": path.name, "sha256": sha256(path), **counts})
        totals.update(counts)
    require(len(records) == 23589, f"预期 23589 条记录，实际 {len(records)}")
    require(totals["empty_header"] == 0 and totals["empty_sequence"] == 0, "GV 存在空标题或空序列")
    require(totals["duplicate_record_ids"] == 0, "GV 存在文件内重复记录 ID")
    groups = defaultdict(list)
    for index, record in enumerate(records):
        groups[record["sequence"]].append(index)
    cross_rows = []
    gvpa_cross = []
    for sequence, indices in groups.items():
        families = sorted({records[i]["family"] for i in indices})
        if len(families) < 2:
            continue
        row = {"sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(), "length": len(sequence), "families": ";".join(families), "record_count": len(indices), "record_ids": ";".join(records[i]["record_id"] for i in indices)}
        cross_rows.append(row)
        for i in indices:
            if records[i]["family"] == "GvpA":
                other_families = [f for f in families if f != "GvpA"]
                other = [records[j] for j in indices if records[j]["family"] != "GvpA"]
                gvpa_cross.append({
                    "gvpa_record_id": records[i]["record_id"], "sequence_sha256": row["sequence_sha256"],
                    "other_families": ";".join(other_families), "other_record_ids": ";".join(r["record_id"] for r in other),
                    "shared_record_id_with_GvpJ": any(r["family"] == "GvpJ" and r["record_id"] == records[i]["record_id"] for r in other),
                })
    require(len(gvpa_cross) == 37, f"预期 GvpA 跨类完全重复 37 条，实际 {len(gvpa_cross)}")
    require(sum(row["shared_record_id_with_GvpJ"] for row in gvpa_cross) == 30, "预期 GvpA 与 GvpJ 共用记录号 30 条")
    write_csv(output / "file_summary.csv", ["family", "file", "sha256", "records", "unique_sequences", "empty_header", "empty_sequence", "duplicate_record_ids", "within_file_duplicate_records", "ambiguous_records", "char_X", "char_B"], summary)
    fields = ["input_order", "family", "source_file", "record_id", "header", "sequence", "length", "ambiguous_characters"]
    write_csv(output / "all_records.csv", fields, records)
    write_csv(output / "cross_family_duplicates.csv", ["sequence_sha256", "length", "families", "record_count", "record_ids"], cross_rows)
    write_csv(output / "gvpa_cross_family_duplicates.csv", ["gvpa_record_id", "sequence_sha256", "other_families", "other_record_ids", "shared_record_id_with_GvpJ"], gvpa_cross)
    a3m_summary = []
    for a3m_path in a3ms:
        a3m_records = read_fasta(a3m_path)
        a3m_empty_header = sum(not r["record_id"] for r in a3m_records)
        a3m_empty_seq = sum(not r["sequence"] for r in a3m_records)
        a3m_summary.append({
            "file": a3m_path.name,
            "size_bytes": a3m_path.stat().st_size,
            "sha256": sha256(a3m_path),
            "records": len(a3m_records),
            "empty_header": a3m_empty_header,
            "empty_sequence": a3m_empty_seq,
        })
    require(all(row["empty_header"] == 0 and row["empty_sequence"] == 0 for row in a3m_summary), "A3M 存在空标题或空序列")
    write_csv(output / "a3m_summary.csv", ["file", "size_bytes", "sha256", "records", "empty_header", "empty_sequence"], a3m_summary)
    result = {
        "schema_version": VERSION, "input_dir": str(input_dir), "fasta_files": len(fastas), "a3m_files": len(a3ms),
        "a3m_total_records": sum(row["records"] for row in a3m_summary),
        "families_excluding_natural_gvp_alias": 15, "total_records_excluding_natural_gvp_alias": len(records),
        "natural_gvp_alias_records": len(read_fasta(input_dir / "natural_gvp.fasta")),
        "counts": dict(totals), "cross_family_distinct_sequence_groups": len(cross_rows),
        "cross_family_unique_sequences": len(groups),
        "gvpa_cross_family_exact_records": len(gvpa_cross),
        "gvpa_shared_record_id_with_gvpj": sum(row["shared_record_id_with_GvpJ"] for row in gvpa_cross),
        "natural_gvp_equals_gvpa": True, "natural_gvp_sha256": sha256(input_dir / "natural_gvp.fasta"),
        "policy": "校验保留所有原始记录。跨文件重复仅标记；聚类和划分仅在 GvpA.fasta 内进行，natural_gvp.fasta 作为别名排除。",
    }
    write_json(output / "validation_summary.json", result)
    return result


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
            raise ValueError("拒绝覆盖符号链接或根目录")
        if not path.is_dir():
            raise ValueError(f"输出路径已存在且不是目录：{path}")
        if any(path.iterdir()):
            if not force:
                raise FileExistsError(f"输出目录非空：{path}；使用新目录或显式 --force")
            check_owned_entries(path, owned_top, owned_sub)


def prepare_output(path: Path, force: bool, owned_top: frozenset[str] = FULL_OWNED_TOP, owned_sub: dict[str, frozenset[str]] | None = FULL_OWNED_SUB) -> None:
    validate_output_target(path, force, owned_top, owned_sub)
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


def cluster_gvpa(input_path: Path, output: Path, args: argparse.Namespace) -> dict:
    output.mkdir(parents=True)
    records = read_fasta(input_path)
    if len(records) != 856:
        raise ValueError(f"GvpA 记录数应为 856，实际 {len(records)}")
    if any(not r["record_id"] or not r["sequence"] for r in records):
        raise ValueError("GvpA 存在空标题或空序列")
    if len({r["record_id"] for r in records}) != len(records):
        raise ValueError("GvpA 存在重复 ID")
    if len({r["sequence"] for r in records}) != len(records):
        raise ValueError("GvpA 存在完全重复，不能直接使用当前无冗余划分函数")
    if any(set(r["sequence"]) - AA20 for r in records):
        raise ValueError("GvpA 存在非 AA20 字符")
    ordered = sorted(records, key=lambda r: r["record_id"])
    prepared = output / "input.fasta"
    write_fasta(prepared, ordered)
    command = [args.mmseqs, "easy-cluster", str(prepared), str(output / "clusters"), str(output / "work"), "--min-seq-id", str(args.min_seq_id), "-c", str(args.coverage), "--cov-mode", str(args.cov_mode), "--cluster-mode", str(args.cluster_mode), "--single-step-clustering", "1", "--threads", str(args.threads)]
    write_json(output / "command.json", command)
    with (output / "mmseqs.log").open("w", encoding="utf-8") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    pairs = []
    with (output / "clusters_cluster.tsv").open(encoding="utf-8", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if len(row) != 2 or not all(row):
                raise ValueError(f"cluster TSV 第 {line_number} 行格式错误")
            pairs.append(row)
    members = [member for _, member in pairs]
    if len(members) != len(set(members)) or set(members) != {r["record_id"] for r in records}:
        raise ValueError("GvpA 聚类成员不完整或不唯一")
    reps = sorted({rep for rep, _ in pairs})
    cluster_id = {rep: i for i, rep in enumerate(reps)}
    member_rep = {member: rep for rep, member in pairs}
    if any(member_rep[rep] != rep for rep in reps):
        raise ValueError("GvpA 聚类代表自身不在对应簇中")
    order = reps.copy()
    random.Random(args.seed).shuffle(order)
    n = len(order)
    val_n = max(1, math.floor(n * 0.1))
    test_n = max(1, math.floor(n * 0.1))
    train_n = n - val_n - test_n
    if train_n < 1:
        raise ValueError("训练簇为空")
    assignment = {}
    for index, rep in enumerate(order):
        assignment[rep] = "train" if index < train_n else "validation" if index < train_n + val_n else "test"
    by_id = {r["record_id"]: r for r in records}
    split_rows = [{"record_id": name, "cluster_id": cluster_id[member_rep[name]], "representative_id": member_rep[name], "split": assignment[member_rep[name]]} for name in sorted(by_id)]
    write_csv(output / "unique_splits.csv", ["record_id", "cluster_id", "representative_id", "split"], split_rows)
    cluster_rows = [{"cluster_id": cluster_id[rep], "representative_id": rep, "unique_size": sum(member_rep[name] == rep for name in by_id), "split": assignment[rep]} for rep in reps]
    write_csv(output / "clusters.csv", ["cluster_id", "representative_id", "unique_size", "split"], cluster_rows)
    for split_name in SPLITS:
        write_fasta(output / f"{split_name}.fasta", [by_id[name] for name in sorted(by_id) if assignment[member_rep[name]] == split_name])
    summary = {
        "schema_version": VERSION, "source": str(input_path), "source_sha256": sha256(input_path), "seed": args.seed,
        "parameters": {key: getattr(args, key) for key in ("min_seq_id", "coverage", "cov_mode", "cluster_mode", "threads")},
        "records": len(records), "clusters": len(reps),
        "split_counts": {s: sum(assignment[member_rep[name]] == s for name in by_id) for s in SPLITS},
        "split_cluster_counts": {s: sum(assignment[rep] == s for rep in reps) for s in SPLITS},
        "method": "GvpA 无完全重复；按簇代表排序编号、seed 打乱；floor(10%) 簇给 validation/test，其余 train。",
        "scope": "保证 MMseqs2 输出的簇不跨集合；不声称任意跨簇序列对均低于相似度阈值。",
    }
    write_json(output / "split_summary.json", summary)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path("data/gv/design/data"))
    parser.add_argument("--output-dir", type=Path, default=Path("data/work/gv_v1"))
    parser.add_argument("--min-seq-id", type=float, default=0.5)
    parser.add_argument("--coverage", type=float, default=0.8)
    parser.add_argument("--cov-mode", type=int, default=0)
    parser.add_argument("--cluster-mode", type=int, default=0)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--mmseqs", default="mmseqs")
    parser.add_argument("--validation-only", action="store_true", help="仅重建 validation/，保留已固定的 gvpa_split/")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    if not 0 <= args.min_seq_id <= 1 or not 0 <= args.coverage <= 1 or args.threads < 1:
        parser.error("相似度/覆盖度须在 [0,1]，threads 必须大于 0")
    if not args.input_dir.is_dir() or not (args.input_dir / "GvpA.fasta").is_file() or not (args.input_dir / "natural_gvp.fasta").is_file():
        parser.error(f"输入目录缺少必需文件（GvpA.fasta / natural_gvp.fasta）：{args.input_dir}")
    if args.validation_only:
        split_summary_path = args.output_dir / "gvpa_split/split_summary.json"
        if not split_summary_path.is_file():
            parser.error("--validation-only 需要已存在的 gvpa_split/split_summary.json")
        split = json.loads(split_summary_path.read_text(encoding="utf-8"))
        if split.get("source_sha256") != sha256(args.input_dir / "GvpA.fasta"):
            parser.error("当前 GvpA.fasta 与已完成划分的 SHA-256 不一致")
        val_target = args.output_dir / "validation"
        validate_output_target(val_target, args.force, VALIDATION_OWNED)
        staging = Path(tempfile.mkdtemp(prefix=".validation.staging_", dir=args.output_dir))
        try:
            validation = validate_gv(args.input_dir, staging)
            atomic_replace_dir(staging, val_target, args.force, VALIDATION_OWNED)
        except BaseException:
            shutil.rmtree(staging, ignore_errors=True)
            raise
        result = {"validation": validation, "gvpa_split": split}
        write_json_atomic(args.output_dir / "manifest.json", result)
    else:
        validate_output_target(args.output_dir, args.force, FULL_OWNED_TOP, FULL_OWNED_SUB)
        args.output_dir.parent.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(prefix=f".{args.output_dir.name}.staging_", dir=args.output_dir.parent))
        try:
            validation = validate_gv(args.input_dir, staging / "validation")
            split = cluster_gvpa(args.input_dir / "GvpA.fasta", staging / "gvpa_split", args)
            result = {"validation": validation, "gvpa_split": split}
            write_json(staging / "manifest.json", result)
            atomic_replace_dir(staging, args.output_dir, args.force, FULL_OWNED_TOP, FULL_OWNED_SUB)
        except BaseException:
            shutil.rmtree(staging, ignore_errors=True)
            raise
    print(json.dumps({"gv_counts": validation["counts"], "cross_family_unique_sequences": validation["cross_family_unique_sequences"], "gvpa_cross_family_exact_records": validation["gvpa_cross_family_exact_records"], "gvpa_shared_record_id_with_gvpj": validation["gvpa_shared_record_id_with_gvpj"], "gvpa_split": split["split_counts"], "gvpa_clusters": split["clusters"]}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, AssertionError, subprocess.CalledProcessError) as exc:
        sys.exit(f"流程失败：{exc}")
