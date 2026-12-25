"""独立复核 GV 全量校验与 GvpA 聚类划分；不读取已有汇总作输入。"""

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import zipfile

AA20 = set("ACDEFGHIKLMNPQRSTVWY")


def read_fasta(path):
    result = []
    name, chunks = None, []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if name is not None:
                result.append((name, "".join(chunks).upper()))
            name, chunks = line[1:], []
        elif line.strip():
            assert name is not None
            chunks.append("".join(line.split()))
    if name is not None:
        result.append((name, "".join(chunks).upper()))
    return result


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def collect_output_sha256(run_dir: Path) -> dict[str, str]:
    return {
        str(path.relative_to(run_dir)): sha256(path)
        for path in sorted(run_dir.rglob("*"))
        if path.is_file()
        and "work" not in path.relative_to(run_dir).parts
        and path.name != "independent_verification.json"
    }


def verify_gv_zip(zip_path: Path, design_dir: Path) -> dict:
    with zipfile.ZipFile(zip_path) as zf:
        bad_member = zf.testzip()
        assert bad_member is None, f"gv.zip CRC 校验失败：{bad_member}"
        zip_design = {}
        for info in zf.infolist():
            if info.filename.startswith("gv/design/") and not info.is_dir():
                rel = info.filename[len("gv/design/"):]
                zip_design[rel] = hashlib.sha256(zf.read(info)).hexdigest()
    local_design = {
        str(p.relative_to(design_dir)): sha256(p)
        for p in sorted(design_dir.rglob("*"))
        if p.is_file()
    }
    assert set(local_design) == set(zip_design), "design 目录文件清单与 gv.zip 不一致"
    mismatches = [k for k in local_design if local_design[k] != zip_design[k]]
    assert not mismatches, f"design 目录文件内容与 gv.zip 不一致：{mismatches[:5]}"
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
    assert len(fastas) == 16
    assert len(a3ms) == 15
    assert (args.input_dir / "natural_gvp.fasta").read_bytes() == (args.input_dir / "GvpA.fasta").read_bytes()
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
            assert name and name not in seen_ids and sequence
            seen_ids.add(name)
            duplicate_records += sequence in seen_seqs
            seen_seqs.add(sequence)
            chars = set(sequence) - AA20
            ambiguous_records += bool(chars)
            ambiguous_chars.update(char for char in chars for _ in range(sequence.count(char)))
            raw.append((path.stem, name, header, sequence))
    assert len(raw) == 23589
    assert duplicate_records == 5776
    assert ambiguous_records == 25
    assert ambiguous_chars == Counter({"X": 89, "B": 1})
    assert len({sequence for _, _, _, sequence in raw}) == 15793
    exported = read_csv(args.run_dir / "validation/all_records.csv")
    assert len(exported) == len(raw)
    for record, source in zip(exported, raw):
        assert (record["family"], record["record_id"], record["header"], record["sequence"]) == source
        assert int(record["length"]) == len(source[3])
    groups = {}
    for family, name, _, sequence in raw:
        groups.setdefault(sequence, []).append((family, name))
    cross = [items for items in groups.values() if len({f for f, _ in items}) > 1]
    gvpa_cross = [items for items in cross if any(f == "GvpA" for f, _ in items)]
    assert len(gvpa_cross) == 37
    shared_j = sum(any(f == "GvpJ" and name == dict(items)["GvpA"] for f, name in items) for items in gvpa_cross)
    assert shared_j == 30
    exported_cross = read_csv(args.run_dir / "validation/gvpa_cross_family_duplicates.csv")
    assert len(exported_cross) == 37
    assert sum(row["shared_record_id_with_GvpJ"] == "True" for row in exported_cross) == 30

    gvpa = read_fasta(args.input_dir / "GvpA.fasta")
    assert len(gvpa) == 856 and len({s for _, s in gvpa}) == 856
    sequences = {h.split()[0]: s for h, s in gvpa}
    pairs = []
    with (args.run_dir / "gvpa_split/clusters_cluster.tsv").open(newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            assert len(row) == 2 and all(name in sequences for name in row)
            pairs.append(row)
    assert len(pairs) == 856
    members = [member for _, member in pairs]
    assert len(set(members)) == 856 and set(members) == set(sequences)
    member_rep = {member: rep for rep, member in pairs}
    assert all(member_rep[rep] == rep for rep in {rep for rep, _ in pairs})
    mapping = {row["record_id"]: row for row in read_csv(args.run_dir / "gvpa_split/unique_splits.csv")}
    assert set(mapping) == set(sequences)
    reps = sorted({rep for rep, _ in pairs})
    rep_to_number = {rep: str(i) for i, rep in enumerate(reps)}
    cluster_split = {}
    for name, row in mapping.items():
        rep = member_rep[name]
        assert row["cluster_id"] == rep_to_number[rep] and row["representative_id"] == rep
        assert row["split"] in ("train", "validation", "test")
        assert cluster_split.setdefault(rep, row["split"]) == row["split"]
    counts = Counter(row["split"] for row in mapping.values())
    assert sum(counts.values()) == 856
    for split in ("train", "validation", "test"):
        records = read_fasta(args.run_dir / f"gvpa_split/{split}.fasta")
        assert {h.split()[0] for h, _ in records} == {name for name, row in mapping.items() if row["split"] == split}
        assert all(sequences[h.split()[0]] == sequence for h, sequence in records)
    for a3m_path in a3ms:
        a3m_records = read_fasta(a3m_path)
        assert a3m_records and all(h.split()[0] and seq for h, seq in a3m_records)
        family_name = a3m_path.stem.removesuffix("_msa")
        if family_name in per_family:
            assert len(a3m_records) == per_family[family_name]

    zip_check = None
    zip_candidate = args.gv_zip
    if zip_candidate is None and args.input_dir == Path("data/gv/design/data") and Path("data/gv.zip").is_file():
        zip_candidate = Path("data/gv.zip")
    if zip_candidate is not None:
        zip_check = verify_gv_zip(zip_candidate, args.input_dir.parent)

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
        "assertions": {"all_fasta_records_reconciled": True, "a3m_files_reconciled": True, "cluster_members_complete": True, "cluster_split_isolation": True, "fasta_content_matches": True, "cross_family_duplicates_verified": True, "gv_zip_design_verified": zip_check is not None},
        "output_sha256": collect_output_sha256(args.run_dir),
    }
    output = args.run_dir / "independent_verification.json"
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({key: result[key] for key in ("status", "records_excluding_natural_alias", "unique_sequences", "within_file_exact_duplicates", "ambiguous_records", "gvpa_cross_family_records", "gvpa_shared_record_id_with_gvpj", "gvpa_clusters", "gvpa_split_counts", "gvpa_split_percentages")}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
