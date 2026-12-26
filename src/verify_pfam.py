"""独立复核 pfam.py 全量产物；从原始输入和 MMseqs2 TSV 重算关键结论。"""

import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

AA20 = set("ACDEFGHIKLMNPQRSTVWY")
SPLITS = ("train", "validation", "test")
SIZES = (100, 1000, 10000)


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


def read_fasta(path: Path) -> dict[str, str]:
    records = {}
    name = None
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
                require(bool(name) and name not in records, f"FASTA 标题为空或重复：{path} {name!r}")
                records[name] = ""
            elif line:
                require(name is not None, f"FASTA 存在无标题序列：{path}")
                records[name] += line
    return records


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def rows(path: Path):
    handle = path.open(encoding="utf-8", newline="")
    try:
        header = handle.readline()
        handle.seek(0)
        delimiter = "\t" if "\t" in header else ","
        yield from csv.DictReader(handle, delimiter=delimiter)
    finally:
        handle.close()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=Path("data/pfam/PF00512.full.sto"))
    parser.add_argument("--run-dir", type=Path, default=Path("data/work/pf00512_v1"))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    root = args.run_dir
    pre_dir, cluster_dir, split_dir = root / "preprocess", root / "cluster", root / "split"

    unique = read_fasta(pre_dir / "unique.fasta")
    require(len(unique) == len(set(unique.values())), "unique.fasta 存在重复序列")
    require(all(seq and set(seq) <= AA20 for seq in unique.values()), "unique.fasta 存在空序列或非 AA20 字符")

    member_cluster = {}
    rep_members = Counter()
    with (cluster_dir / "clusters_cluster.tsv").open(encoding="utf-8", newline="") as handle:
        for rep, member in csv.reader(handle, delimiter="\t"):
            require(rep in unique and member in unique and member not in member_cluster, f"聚类 TSV 成员非法或重复：{rep}/{member}")
            member_cluster[member] = rep
            rep_members[rep] += 1
    require(set(member_cluster) == set(unique), "聚类成员集合与 unique.fasta 不一致")
    require(set(rep_members) <= set(member_cluster), "存在不在成员集合中的聚类代表")
    require(all(member_cluster[rep] == rep for rep in rep_members), "聚类代表未映射到自身")

    rep_fasta = read_fasta(cluster_dir / "clusters_rep_seq.fasta")
    require(set(rep_fasta) == set(rep_members), "clusters_rep_seq.fasta ID 与聚类代表不一致")
    require(all(rep_fasta[rep] == unique[rep] for rep in rep_members), "clusters_rep_seq.fasta 序列内容与预处理不一致")

    # all_seqs 含按簇重复的代表 ID；至少保证每个唯一 ID 均出现且序列内容一致。
    # 正式成员关系只以 clusters_cluster.tsv 为准，不用该辅助 FASTA 推断簇大小。
    all_seq_ids = set()
    current_name = None
    with (cluster_dir / "clusters_all_seqs.fasta").open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                current_name = line[1:]
                require(current_name in unique, f"clusters_all_seqs.fasta 含未知 ID：{current_name}")
                all_seq_ids.add(current_name)
            elif line:
                require(current_name is not None and line == unique[current_name], f"clusters_all_seqs.fasta 序列内容不符：{current_name}")
    require(all_seq_ids == set(unique), "clusters_all_seqs.fasta 未完整覆盖唯一序列")

    split_rows = list(rows(split_dir / "unique_splits.tsv"))
    require(len(split_rows) == len(unique), "unique_splits.tsv 行数与唯一序列数不符")
    require(len({r["record_id"] for r in split_rows}) == len(unique), "unique_splits.tsv 存在重复 record_id")
    mapping = {r["record_id"]: r for r in split_rows}
    require(set(mapping) == set(unique), "unique_splits.tsv ID 集合与唯一序列不符")

    numeric_cluster_ids = {rep: index for index, rep in enumerate(sorted(rep_members))}
    cluster_split = {}
    for name, row in mapping.items():
        require(int(row["cluster_id"]) == numeric_cluster_ids[member_cluster[name]], f"簇编号不匹配：{name}")
        require(row["split"] in SPLITS, f"划分标签非法：{row['split']}")
        previous = cluster_split.setdefault(row["cluster_id"], row["split"])
        require(previous == row["split"], f"存在跨集合泄漏的簇：{row['cluster_id']}")

    cluster_rows = list(rows(split_dir / "clusters.tsv"))
    require(len(cluster_rows) == len(rep_members) == len(cluster_split), "clusters.tsv 簇数不一致")
    for row in cluster_rows:
        rep = row["representative_id"]
        require(int(row["cluster_id"]) == numeric_cluster_ids[rep], f"clusters.tsv 编号与代表不符：{rep}")
        require(int(row["unique_size"]) == rep_members[rep], f"clusters.tsv 簇大小不符：{rep}")
        require(row["split"] == cluster_split[str(numeric_cluster_ids[rep])], f"clusters.tsv 划分标签不符：{rep}")
        require(mapping[rep]["split"] == row["split"], f"聚类代表划分与 unique_splits.tsv 不符：{rep}")

    fasta_sets = {s: read_fasta(split_dir / f"{s}.fasta") for s in SPLITS}
    for split_name, records in fasta_sets.items():
        expected = {name for name, row in mapping.items() if row["split"] == split_name}
        require(set(records) == expected, f"{split_name}.fasta ID 集合与清单不符")
        require(all(records[name] == unique[name] for name in records), f"{split_name}.fasta 序列内容与预处理不符")

    train_all = read_fasta(split_dir / "train_all.fasta")
    require(train_all == fasta_sets["train"], "train_all.fasta 与 train.fasta 不一致")

    subset_sets = {}
    previous = set()
    for size in SIZES:
        records = read_fasta(split_dir / f"train_{size}.fasta")
        require(len(records) == size, f"train_{size}.fasta 规模不等于 {size}")
        require(previous < set(records) <= set(train_all), f"train_{size}.fasta 严格嵌套关系不成立")
        require(all(records[name] == unique[name] for name in records), f"train_{size}.fasta 序列内容不符")
        subset_sets[size] = set(records)
        previous = set(records)
    for name, row in mapping.items():
        expected_sizes = ";".join(str(size) for size in SIZES if name in subset_sets[size])
        require(row["train_subset_size"] == expected_sizes, f"train_subset_size 标签不符：{name}")

    status_counts = Counter()
    raw_split_counts = Counter()
    reason_counts = Counter()
    first_rep = {}
    source_count = 0
    declared_count = None
    with args.input.open(encoding="ascii") as source, \
         (pre_dir / "records.tsv").open(encoding="utf-8", newline="") as pre_handle, \
         (split_dir / "all_records.tsv").open(encoding="utf-8", newline="") as all_handle:
        pre_delim = "\t" if "\t" in pre_handle.readline() else ","
        pre_handle.seek(0)
        all_delim = "\t" if "\t" in all_handle.readline() else ","
        all_handle.seek(0)
        pre_rows = csv.DictReader(pre_handle, delimiter=pre_delim)
        all_rows = csv.DictReader(all_handle, delimiter=all_delim)
        for source_line in source:
            if source_line.startswith("#=GF SQ"):
                declared_count = int(source_line.split()[2])
            if not source_line.strip() or source_line.startswith("#") or source_line.startswith("//"):
                continue
            source_count += 1
            name, aligned = source_line.split()
            sequence = aligned.replace(".", "").replace("-", "").upper()
            pre = next(pre_rows, None)
            final = next(all_rows, None)
            require(pre is not None and final is not None, f"第 {source_count} 条记录在预处理或最终表中缺失")
            require(int(pre["input_order"]) == source_count, f"input_order 错位：{name}")
            require(pre["record_id"] == final["record_id"] == name, f"record_id 不匹配：{name}")
            require(pre["sequence"] == final["sequence"] == sequence, f"序列内容不匹配：{name}")
            require(int(pre["length"]) == int(final["length"]) == len(sequence), f"序列长度不匹配：{name}")
            reasons = []
            if not sequence:
                reasons.append("empty_after_ungap")
            ambiguous = sorted(set(sequence) - AA20)
            if ambiguous:
                reasons.append("ambiguous:" + "".join(ambiguous))
            require(pre["reason"] == final["reason"] == ";".join(reasons), f"排除原因不匹配：{name}")
            for reason in reasons:
                reason_counts[reason.split(":", 1)[0]] += 1
            if reasons:
                require(pre["status"] == final["status"] == "excluded", f"排除状态不匹配：{name}")
                require(final["split"] == "excluded" and not final["cluster_id"], f"排除记录归属错误：{name}")
                require(not pre["representative_id"] and not final["representative_id"], f"排除记录不应有代表 ID：{name}")
                status_counts["excluded"] += 1
                raw_split_counts["excluded"] += 1
                continue
            representative = first_rep.setdefault(sequence, name)
            expected_status = "unique" if representative == name else "duplicate"
            require(pre["status"] == final["status"] == expected_status, f"去重状态不匹配：{name}")
            require(pre["representative_id"] == final["representative_id"] == representative, f"代表 ID 不匹配：{name}")
            expected = mapping[representative]
            require(final["cluster_id"] == expected["cluster_id"], f"重复记录未继承簇：{name}")
            require(final["split"] == expected["split"], f"重复记录未继承划分：{name}")
            require(final["train_subset_size"] == expected["train_subset_size"], f"重复记录未继承子集标签：{name}")
            status_counts[expected_status] += 1
            raw_split_counts[expected["split"]] += 1
        require(next(pre_rows, None) is None and next(all_rows, None) is None, "records.tsv 或 all_records.tsv 存在多余行")

    require(declared_count is not None, "Stockholm 缺少 #=GF SQ 声明")
    require(source_count == sum(status_counts.values()) == declared_count, f"总记录数不符：SQ={declared_count}，实际={source_count}")
    require(status_counts["unique"] == len(unique) and len(first_rep) == len(unique), "唯一序列计数不符")
    require(status_counts["unique"] + status_counts["duplicate"] == sum(raw_split_counts[s] for s in SPLITS), "有效记录总数与三分集归属不符")

    unique_counts = Counter(row["split"] for row in split_rows)
    cluster_counts = Counter(cluster_split.values())
    total = len(unique)
    percentages = {s: unique_counts[s] / total * 100 for s in SPLITS}
    required = [
        pre_dir / "records.tsv", pre_dir / "unique.fasta", pre_dir / "preprocess_summary.json",
        cluster_dir / "clusters_cluster.tsv", cluster_dir / "clusters_rep_seq.fasta", cluster_dir / "clusters_all_seqs.fasta",
        cluster_dir / "command.json", cluster_dir / "mmseqs.log", split_dir / "all_records.tsv",
        split_dir / "unique_splits.tsv", split_dir / "clusters.tsv", split_dir / "split_summary.json",
        split_dir / "train_all.fasta", *(split_dir / f"{s}.fasta" for s in SPLITS),
        *(split_dir / f"train_{size}.fasta" for size in SIZES), root / "manifest.json",
    ]
    required_checks = {
        "all_source_records_reconciled": True,
        "all_sequence_content_recalculated": True,
        "excluded_records_retained": True,
        "duplicate_representative_and_split_inheritance": True,
        "mmseqs_members_complete_and_unique": True,
        "cluster_split_isolation": True,
        "fasta_matches_manifest": True,
        "nested_train_subsets": True,
    }
    require(all(required_checks.values()), "存在未通过的必需审计项")

    result = {
        "status": "passed", "method": "独立流式逐行比较原始 Stockholm、预处理 TSV、MMseqs2 TSV 与全部最终 FASTA/划分清单。",
        "source_records": source_count, "source_sha256": sha256(args.input),
        "record_status_counts": dict(status_counts), "exclusion_reason_counts": dict(reason_counts),
        "raw_record_split_counts_including_duplicates": dict(raw_split_counts),
        "unique_sequences": len(unique), "clusters": len(rep_members),
        "split_unique_counts": dict(unique_counts), "split_cluster_counts": dict(cluster_counts),
        "split_unique_percentages": percentages,
        "train_subset_counts": {str(size): len(subset_sets[size]) for size in SIZES},
        "required_checks": required_checks,
        "assertions": {**required_checks, "cross_cluster_pairwise_identity_guarantee": False},
        "output_sha256": {path.relative_to(root).as_posix(): sha256(path) for path in required},
    }
    output = args.output or split_dir / "independent_verification.json"
    write_json_atomic(output, result)
    print(json.dumps({k: result[k] for k in ("status", "source_records", "record_status_counts", "unique_sequences", "clusters", "split_unique_counts", "split_unique_percentages", "train_subset_counts")}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as exc:
        sys.exit(f"独立审计失败：{exc}")
