"""独立复核 GV 全量校验与 GvpA 聚类划分；不读取已有汇总作输入。"""

import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import zipfile

AA20 = set("ACDEFGHIKLMNPQRSTVWY")


def require(condition: bool, message: str = "审计校验失败") -> None:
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


def read_fasta(path: Path) -> list[tuple[str, str]]:
    result = []
    name, chunks = None, []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if name is not None:
                result.append((name, "".join(chunks).upper()))
            name, chunks = line[1:], []
        elif line.strip():
            require(name is not None, f"{path} 存在无标题序列行")
            chunks.append("".join(line.split()))
    if name is not None:
        result.append((name, "".join(chunks).upper()))
    return result


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def collect_output_sha256(run_dir: Path) -> dict[str, str]:
    return {
        path.relative_to(run_dir).as_posix(): sha256(path)
        for path in sorted(run_dir.rglob("*"))
        if path.is_file()
        and "work" not in path.relative_to(run_dir).parts
        and path.name != "independent_verification.json"
    }


def verify_gv_zip(zip_path: Path, design_dir: Path) -> dict:
    with zipfile.ZipFile(zip_path) as zf:
        bad_member = zf.testzip()
        require(bad_member is None, f"gv.zip CRC 校验失败：{bad_member}")
        zip_design = {}
        for info in zf.infolist():
            if info.filename.startswith("gv/design/") and not info.is_dir():
                rel = info.filename[len("gv/design/"):]
                zip_design[rel] = hashlib.sha256(zf.read(info)).hexdigest()
    local_design = {
        p.relative_to(design_dir).as_posix(): sha256(p)
        for p in sorted(design_dir.rglob("*"))
        if p.is_file()
    }
    require(set(local_design) == set(zip_design), "design 目录文件清单与 gv.zip 不一致")
    mismatches = [k for k in local_design if local_design[k] != zip_design[k]]
    require(not mismatches, f"design 目录文件内容与 gv.zip 不一致：{mismatches[:5]}")
    return {
        "zip_path": str(zip_path),
        "zip_size_bytes": zip_path.stat().st_size,
        "zip_sha256": sha256(zip_path),
        "crc_ok": True,
        "design_files_checked": len(local_design),
        "design_sha256_mismatches": 0,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=Path("data/gv/design/data"))
    parser.add_argument("--run-dir", type=Path, default=Path("data/work/gv_v1"))
    parser.add_argument("--gv-zip", type=Path, default=None, help="可选：原始 gv.zip 路径，核对 CRC 与 design 目录 119 个文件一致性")
    args = parser.parse_args()

    fastas = sorted(args.input_dir.glob("*.fasta"))
    a3ms = sorted(args.input_dir.glob("*.a3m"))
    require(len(fastas) == 16, f"预期 16 份 FASTA，实际 {len(fastas)}")
    require(len(a3ms) == 15, f"预期 15 份 A3M，实际 {len(a3ms)}")
    require((args.input_dir / "natural_gvp.fasta").read_bytes() == (args.input_dir / "GvpA.fasta").read_bytes(), "natural_gvp.fasta 与 GvpA.fasta 字节不一致")

    raw = []
    per_family = Counter()
    duplicate_records = 0
    ambiguous_records = 0
    ambiguous_chars = Counter()
    for path in fastas:
        if path.name == "natural_gvp.fasta":
            continue
        records = read_fasta(path)
        per_family[path.stem] = len(records)
        seen_ids, seen_seqs = set(), set()
        for header, sequence in records:
            name = header.split()[0] if header.strip() else ""
            require(bool(name) and name not in seen_ids and bool(sequence), f"{path.name} 存在空标题、空序列或重复 ID：{name!r}")
            seen_ids.add(name)
            duplicate_records += sequence in seen_seqs
            seen_seqs.add(sequence)
            chars = set(sequence) - AA20
            ambiguous_records += bool(chars)
            ambiguous_chars.update(char for char in chars for _ in range(sequence.count(char)))
            raw.append((path.stem, name, header, sequence))

    require(len(raw) == 23589, f"预期 23589 条记录，实际 {len(raw)}")
    require(duplicate_records == 5776, f"预期文件内重复 5776 条，实际 {duplicate_records}")
    require(ambiguous_records == 25, f"预期模糊记录 25 条，实际 {ambiguous_records}")
    require(ambiguous_chars == Counter({"X": 89, "B": 1}), f"模糊字符计数不符：{dict(ambiguous_chars)}")
    require(len({sequence for _, _, _, sequence in raw}) == 15793, "跨类去重唯一序列数不等于 15793")

    exported = read_csv(args.run_dir / "validation/all_records.csv")
    require(len(exported) == len(raw), f"all_records.csv 行数不符：导出 {len(exported)} vs 原始 {len(raw)}")
    for record, source in zip(exported, raw):
        require((record["family"], record["record_id"], record["header"], record["sequence"]) == source, f"all_records.csv 记录不匹配：{source[0]}/{source[1]}")
        require(int(record["length"]) == len(source[3]), f"all_records.csv 长度不匹配：{source[0]}/{source[1]}")

    groups = {}
    for family, name, _, sequence in raw:
        groups.setdefault(sequence, []).append((family, name))
    cross = [items for items in groups.values() if len({f for f, _ in items}) > 1]
    gvpa_cross = [items for items in cross if any(f == "GvpA" for f, _ in items)]
    require(len(gvpa_cross) == 37, f"预期 GvpA 跨类完全重复 37 条，实际 {len(gvpa_cross)}")
    shared_j = sum(
        any(f == "GvpJ" and name in {gn for gf, gn in items if gf == "GvpA"} for f, name in items)
        for items in gvpa_cross
    )
    require(shared_j == 30, f"预期 GvpA 与 GvpJ 共用记录号 30 条，实际 {shared_j}")

    exported_cross = read_csv(args.run_dir / "validation/gvpa_cross_family_duplicates.csv")
    require(len(exported_cross) == 37, f"gvpa_cross_family_duplicates.csv 行数应为 37，实际 {len(exported_cross)}")
    require(sum(row["shared_record_id_with_GvpJ"] == "True" for row in exported_cross) == 30, "gvpa_cross_family_duplicates.csv 中与 GvpJ 共用记录号数不等于 30")

    gvpa = read_fasta(args.input_dir / "GvpA.fasta")
    require(len(gvpa) == 856 and len({s for _, s in gvpa}) == 856, "GvpA.fasta 应为 856 条唯一序列")
    sequences = {h.split()[0]: s for h, s in gvpa}

    pairs = []
    with (args.run_dir / "gvpa_split/clusters_cluster.tsv").open(encoding="utf-8", newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            require(len(row) == 2 and all(name in sequences for name in row), f"GvpA 聚类 TSV 行非法：{row}")
            pairs.append(row)
    require(len(pairs) == 856, f"GvpA 聚类 TSV 行数应为 856，实际 {len(pairs)}")
    members = [member for _, member in pairs]
    require(len(set(members)) == 856 and set(members) == set(sequences), "GvpA 聚类成员不完整或不唯一")
    member_rep = {member: rep for rep, member in pairs}
    require(all(member_rep[rep] == rep for rep in {rep for rep, _ in pairs}), "GvpA 聚类代表未映射到自身")

    mapping = {row["record_id"]: row for row in read_csv(args.run_dir / "gvpa_split/unique_splits.csv")}
    require(set(mapping) == set(sequences), "GvpA unique_splits.csv 与输入序列集合不一致")
    reps = sorted({rep for rep, _ in pairs})
    rep_to_number = {rep: str(i) for i, rep in enumerate(reps)}
    cluster_split = {}
    for name, row in mapping.items():
        rep = member_rep[name]
        require(row["cluster_id"] == rep_to_number[rep] and row["representative_id"] == rep, f"GvpA 簇编号或代表不匹配：{name}")
        require(row["split"] in ("train", "validation", "test"), f"GvpA 划分标签非法：{row['split']}")
        require(cluster_split.setdefault(rep, row["split"]) == row["split"], f"GvpA 簇跨集合泄漏：{rep}")

    counts = Counter(row["split"] for row in mapping.values())
    require(sum(counts.values()) == 856, "GvpA 三分集总数不等于 856")
    for split in ("train", "validation", "test"):
        records = read_fasta(args.run_dir / f"gvpa_split/{split}.fasta")
        require({h.split()[0] for h, _ in records} == {name for name, row in mapping.items() if row["split"] == split}, f"GvpA {split}.fasta ID 集合与清单不符")
        require(all(sequences[h.split()[0]] == sequence for h, sequence in records), f"GvpA {split}.fasta 序列内容与原始输入不符")

    for a3m_path in a3ms:
        a3m_records = read_fasta(a3m_path)
        require(bool(a3m_records) and all(h.split()[0] and seq for h, seq in a3m_records), f"{a3m_path.name} 为空或存在空记录")
        family_name = a3m_path.stem.removesuffix("_msa")
        if family_name in per_family:
            require(len(a3m_records) == per_family[family_name], f"{a3m_path.name} 记录数与对应 FASTA 不一致")

    zip_check = None
    zip_candidate = args.gv_zip
    if zip_candidate is None and args.input_dir == Path("data/gv/design/data") and Path("data/gv.zip").is_file():
        zip_candidate = Path("data/gv.zip")
    if zip_candidate is not None:
        zip_check = verify_gv_zip(zip_candidate, args.input_dir.parent)

    required_checks = {
        "all_fasta_records_reconciled": True,
        "a3m_files_reconciled": True,
        "cluster_members_complete": True,
        "cluster_split_isolation": True,
        "fasta_content_matches": True,
        "cross_family_duplicates_verified": True,
    }
    optional_checks = {
        "gv_zip_design_verified": {
            "executed": zip_check is not None,
            "passed": zip_check is not None,
        }
    }
    require(all(required_checks.values()), "存在未通过的必需审计项")

    result = {
        "status": "passed", "records_excluding_natural_alias": len(raw),
        "families": len(per_family), "family_counts": dict(sorted(per_family.items())),
        "a3m_files_verified": len(a3ms),
        "within_file_exact_duplicates": duplicate_records, "unique_sequences": len(groups),
        "ambiguous_records": ambiguous_records, "ambiguous_character_counts": dict(ambiguous_chars),
        "gvpa_cross_family_records": len(gvpa_cross), "gvpa_shared_record_id_with_gvpj": shared_j,
        "gvpa_clusters": len(reps), "gvpa_split_counts": dict(counts),
        "gvpa_split_percentages": {s: counts[s] / 856 * 100 for s in ("train", "validation", "test")},
        "gv_zip_verification": zip_check,
        "required_checks": required_checks,
        "optional_checks": optional_checks,
        "assertions": {**required_checks, "gv_zip_design_verified": zip_check is not None},
        "output_sha256": collect_output_sha256(args.run_dir),
    }
    output = args.run_dir / "independent_verification.json"
    write_json_atomic(output, result)
    print(json.dumps({key: result[key] for key in ("status", "records_excluding_natural_alias", "unique_sequences", "within_file_exact_duplicates", "ambiguous_records", "gvpa_cross_family_records", "gvpa_shared_record_id_with_gvpj", "gvpa_clusters", "gvpa_split_counts", "gvpa_split_percentages")}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, zipfile.BadZipFile) as exc:
        sys.exit(f"独立审计失败：{exc}")
