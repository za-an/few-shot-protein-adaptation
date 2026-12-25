"""独立复核 pfam.py 全量产物；从原始输入和 MMseqs2 TSV 重算关键结论。"""

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

AA20 = set("ACDEFGHIKLMNPQRSTVWY")
SPLITS = ("train", "validation", "test")
SIZES = (100, 1000, 10000)


def read_fasta(path):
    records = {}
    name = None
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
                assert name and name not in records, (path, name)
                records[name] = ""
            elif line:
                assert name is not None
                records[name] += line
    return records


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def rows(path):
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
    assert len(unique) == len(set(unique.values()))
    assert all(seq and set(seq) <= AA20 for seq in unique.values())

    member_cluster = {}
    rep_members = Counter()
    with (cluster_dir / "clusters_cluster.tsv").open(encoding="utf-8", newline="") as handle:
        for rep, member in csv.reader(handle, delimiter="\t"):
            assert rep in unique and member in unique and member not in member_cluster
            member_cluster[member] = rep
            rep_members[rep] += 1
    assert set(member_cluster) == set(unique)
    assert set(rep_members) <= set(member_cluster)
    assert all(member_cluster[rep] == rep for rep in rep_members)
    rep_fasta = read_fasta(cluster_dir / "clusters_rep_seq.fasta")
    assert set(rep_fasta) == set(rep_members)
    assert all(rep_fasta[rep] == unique[rep] for rep in rep_members)
    # all_seqs 含按簇重复的代表 ID；至少保证每个唯一 ID 均出现且序列内容一致。
    # 正式成员关系只以 clusters_cluster.tsv 为准，不用该辅助 FASTA 推断簇大小。
    all_seq_ids = set()
    current_name = None
    with (cluster_dir / "clusters_all_seqs.fasta").open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                current_name = line[1:]
                assert current_name in unique
                all_seq_ids.add(current_name)
            elif line:
                assert line == unique[current_name]
    assert all_seq_ids == set(unique)

    split_rows = list(rows(split_dir / "unique_splits.tsv"))
    assert len(split_rows) == len(unique)
    assert len({r["record_id"] for r in split_rows}) == len(unique)
    mapping = {r["record_id"]: r for r in split_rows}
    assert set(mapping) == set(unique)
    numeric_cluster_ids = {rep: index for index, rep in enumerate(sorted(rep_members))}
    cluster_split = {}
    for name, row in mapping.items():
        assert int(row["cluster_id"]) == numeric_cluster_ids[member_cluster[name]]
        assert row["split"] in SPLITS
        previous = cluster_split.setdefault(row["cluster_id"], row["split"])
        assert previous == row["split"]
    cluster_rows = list(rows(split_dir / "clusters.tsv"))
    assert len(cluster_rows) == len(rep_members) == len(cluster_split)
    for row in cluster_rows:
        rep = row["representative_id"]
        # clusters.tsv 使用数字 ID，unique_splits.tsv 使用代表 ID；按排序后的代表清单核对编号。
        assert int(row["cluster_id"]) == numeric_cluster_ids[rep]
        assert int(row["unique_size"]) == rep_members[rep]
        assert row["split"] == cluster_split[str(numeric_cluster_ids[rep])]
        assert mapping[rep]["split"] == row["split"]

    fasta_sets = {s: read_fasta(split_dir / f"{s}.fasta") for s in SPLITS}
    for split_name, records in fasta_sets.items():
        expected = {name for name, row in mapping.items() if row["split"] == split_name}
        assert set(records) == expected
        assert all(records[name] == unique[name] for name in records)
    train_all = read_fasta(split_dir / "train_all.fasta")
    assert train_all == fasta_sets["train"]
    subset_sets = {}
    previous = set()
    for size in SIZES:
        records = read_fasta(split_dir / f"train_{size}.fasta")
        assert len(records) == size
        assert previous < set(records) <= set(train_all)
        assert all(records[name] == unique[name] for name in records)
        subset_sets[size] = set(records)
        previous = set(records)
    for name, row in mapping.items():
        expected_sizes = ";".join(str(size) for size in SIZES if name in subset_sets[size])
        assert row["train_subset_size"] == expected_sizes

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
            assert pre is not None and final is not None
            assert int(pre["input_order"]) == source_count
            assert pre["record_id"] == final["record_id"] == name
            assert pre["sequence"] == final["sequence"] == sequence
            assert int(pre["length"]) == int(final["length"]) == len(sequence)
            reasons = []
            if not sequence:
                reasons.append("empty_after_ungap")
            ambiguous = sorted(set(sequence) - AA20)
            if ambiguous:
                reasons.append("ambiguous:" + "".join(ambiguous))
            assert pre["reason"] == final["reason"] == ";".join(reasons)
            for reason in reasons:
                reason_counts[reason.split(":", 1)[0]] += 1
            if reasons:
                assert pre["status"] == final["status"] == "excluded"
                assert final["split"] == "excluded" and not final["cluster_id"]
                assert not pre["representative_id"] and not final["representative_id"]
                status_counts["excluded"] += 1
                raw_split_counts["excluded"] += 1
                continue
            representative = first_rep.setdefault(sequence, name)
            expected_status = "unique" if representative == name else "duplicate"
            assert pre["status"] == final["status"] == expected_status
            assert pre["representative_id"] == final["representative_id"] == representative
            expected = mapping[representative]
            assert final["cluster_id"] == expected["cluster_id"]
            assert final["split"] == expected["split"]
            assert final["train_subset_size"] == expected["train_subset_size"]
            status_counts[expected_status] += 1
            raw_split_counts[expected["split"]] += 1
        assert next(pre_rows, None) is None and next(all_rows, None) is None
    assert declared_count is not None
    assert source_count == sum(status_counts.values()) == declared_count
    assert status_counts["unique"] == len(unique)
    assert len(first_rep) == len(unique)
    assert status_counts["unique"] + status_counts["duplicate"] == sum(raw_split_counts[s] for s in SPLITS)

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
    result = {
        "status": "passed", "method": "独立流式逐行比较原始 Stockholm、预处理 TSV、MMseqs2 TSV 与全部最终 FASTA/划分清单。",
        "source_records": source_count, "source_sha256": sha256(args.input),
        "record_status_counts": dict(status_counts), "exclusion_reason_counts": dict(reason_counts),
        "raw_record_split_counts_including_duplicates": dict(raw_split_counts),
        "unique_sequences": len(unique), "clusters": len(rep_members),
        "split_unique_counts": dict(unique_counts), "split_cluster_counts": dict(cluster_counts),
        "split_unique_percentages": percentages,
        "train_subset_counts": {str(size): len(subset_sets[size]) for size in SIZES},
        "assertions": {
            "all_source_records_reconciled": True, "all_sequence_content_recalculated": True,
            "excluded_records_retained": True, "duplicate_representative_and_split_inheritance": True,
            "mmseqs_members_complete_and_unique": True, "cluster_split_isolation": True,
            "fasta_matches_manifest": True, "nested_train_subsets": True,
            "cross_cluster_pairwise_identity_guarantee": False,
        },
        "output_sha256": {str(path.relative_to(root)): sha256(path) for path in required},
    }
    text = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    output = args.output or split_dir / "independent_verification.json"
    output.write_text(text, encoding="utf-8")
    print(json.dumps({k: result[k] for k in ("status", "source_records", "record_status_counts", "unique_sequences", "clusters", "split_unique_counts", "split_unique_percentages", "train_subset_counts")}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
