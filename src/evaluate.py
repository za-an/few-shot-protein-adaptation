"""统一评测自然/生成序列的合法性、多样性、新颖性和训练记忆。

依赖：HMMER、Biopython。局部一致度使用 BLOSUM62、open=-11、extend=-1；
identity = 局部比对一致残基数 / 较短序列长度。同分取第一条最优比对，
最近邻同分取训练 FASTA 第一条。精确复现按完整序列相等独立计算。
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import tempfile

VERSION = "1.0.0"
AA20 = frozenset("ACDEFGHIKLMNPQRSTVWY")
EVAL_OWNED_TOP = frozenset({"metrics.json", "hmm", "nearest_training", "pairwise"})
EVAL_OWNED_SUB = {
    "hmm": frozenset({
        "profile.hmm", "profile.hmm.h3f", "profile.hmm.h3i", "profile.hmm.h3m", "profile.hmm.h3p",
        "hmmpress.log", "command.json", "hmmsearch.log", "hits.tbl", "per_sequence.csv", "summary.json",
    }),
    "nearest_training": frozenset({"per_sequence.csv", "summary.json"}),
    "pairwise": frozenset({"pairwise_identities.csv", "summary.json"}),
}


def require(condition: bool, message: str = "校验失败") -> None:
    if not condition:
        raise ValueError(message)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    name = None
    chunks = []
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                name = line[1:].strip()
                if not name:
                    raise ValueError(f"{path}:{line_number} 标题为空")
                chunks = []
            elif line:
                if name is None:
                    raise ValueError(f"{path}:{line_number} 序列在标题之前")
                chunks.append("".join(line.split()))
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    if not records or any(not sequence for _, sequence in records):
        raise ValueError(f"FASTA 无记录或存在空序列：{path}")
    names = [header.split()[0] for header, _ in records]
    if len(set(names)) != len(names):
        raise ValueError(f"标题首个字段必须唯一，重复序列另给唯一 ID：{path}")
    return records


def stats(values: list[float]) -> dict:
    if not values:
        return {"count": 0}
    ordered = sorted(values)
    def percentile(p: float) -> float:
        position = (len(ordered) - 1) * p
        low, high = math.floor(position), math.ceil(position)
        return ordered[low] + (ordered[high] - ordered[low]) * (position - low)
    return {"count": len(values), "mean": statistics.fmean(values), "median": statistics.median(values), "min": ordered[0], "max": ordered[-1], "q25": percentile(0.25), "q75": percentile(0.75)}


def run(command: list[str], log: Path) -> None:
    with log.open("w", encoding="utf-8") as handle:
        subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True)


def hmm_metrics(query: Path, hmm: Path, output: Path, threshold: float, threads: int) -> dict:
    output.mkdir(parents=True)
    profile = output / "profile.hmm"
    if hmm.suffix == ".gz":
        with gzip.open(hmm, "rb") as src, profile.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    else:
        shutil.copyfile(hmm, profile)
    run(["hmmpress", "-f", str(profile)], output / "hmmpress.log")
    command = ["hmmsearch", "--cpu", str(threads), "--tblout", str(output / "hits.tbl"), str(profile), str(query)]
    write_json(output / "command.json", command)
    run(command, output / "hmmsearch.log")
    hits = {}
    with (output / "hits.tbl").open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split(None, 18)
            if len(fields) < 19:
                raise ValueError("HMMER tblout 字段不足")
            name, evalue = fields[0], float(fields[4])
            if name not in hits or evalue < hits[name]["full_sequence_evalue"]:
                hits[name] = {"full_sequence_evalue": evalue, "full_sequence_score": float(fields[5]), "best_domain_evalue": float(fields[7])}
    rows = []
    for index, (header, _) in enumerate(read_fasta(query), 1):
        name = header.split()[0]
        hit = hits.get(name)
        row = {"input_order": index, "record_id": name, "hmm_hit": hit is not None, "hmm_pass": hit is not None and hit["full_sequence_evalue"] < threshold}
        row.update(hit or {"full_sequence_evalue": "", "full_sequence_score": "", "best_domain_evalue": ""})
        rows.append(row)
    with (output / "per_sequence.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    passed = sum(row["hmm_pass"] for row in rows)
    result = {"evaluated_records": len(rows), "hmm_hits": len(hits), "hmm_pass_records": passed, "hmm_pass_rate": passed / len(rows), "evalue_threshold": threshold, "evalue_field": "full_sequence_evalue", "hmm_sha256": sha256(hmm)}
    write_json(output / "summary.json", result)
    return result


def make_aligner():
    try:
        from Bio import Align
        from Bio.Align import substitution_matrices
    except ImportError as exc:
        raise RuntimeError("一致度计算需要 Biopython，请先激活已安装 src/requirements.txt 依赖的 Python 环境") from exc
    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.mode = "local"
    return aligner


def sanitize_for_matrix(sequence: str, alphabet: frozenset[str]) -> str:
    if set(sequence) <= alphabet:
        return sequence
    return "".join(ch if ch in alphabet else "X" for ch in sequence)


def alignment_matches(aligner, left: str, right: str, alphabet: frozenset[str] | None = None) -> tuple[int, int]:
    allowed = alphabet if alphabet is not None else frozenset(aligner.substitution_matrix.alphabet)
    scored_left = sanitize_for_matrix(left, allowed)
    scored_right = sanitize_for_matrix(right, allowed)
    alignments = aligner.align(scored_left, scored_right)
    alignment = next(iter(alignments), None)
    if alignment is None:
        return 0, 0
    matches = aligned_residues = 0
    for (ls, le), (rs, re) in zip(*alignment.aligned):
        require(le - ls == re - rs, "局部比对片段长度不一致")
        matches += sum(a == b for a, b in zip(left[ls:le], right[rs:re]))
        aligned_residues += le - ls
    return matches, aligned_residues


def nearest_metrics(query: Path, training: Path, output: Path) -> dict:
    output.mkdir(parents=True)
    aligner = make_aligner()
    alphabet = frozenset(aligner.substitution_matrix.alphabet)
    queries, targets = read_fasta(query), read_fasta(training)
    target_sequences = [sequence for _, sequence in targets]
    target_set = set(target_sequences)
    rows = []
    for index, (header, sequence) in enumerate(queries, 1):
        best = None
        for target_index, (target_header, target) in enumerate(targets):
            matches, aligned = alignment_matches(aligner, sequence, target, alphabet)
            identity = matches / min(len(sequence), len(target))
            if best is None or identity > best["nearest_identity"]:
                best = {"training_record_id": target_header.split()[0], "training_input_order": target_index + 1, "nearest_identity": identity, "identical_residues": matches, "alignment_length": aligned, "query_length": len(sequence), "training_length": len(target)}
        require(best is not None and 0 <= best["nearest_identity"] <= 1, "最近邻一致度超出 [0, 1]")
        rows.append({"input_order": index, "record_id": header.split()[0], **best, "exact_training_match": sequence in target_set})
    with (output / "per_sequence.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    exact = sum(row["exact_training_match"] for row in rows)
    result = {"evaluated_records": len(rows), "algorithm": "Biopython PairwiseAligner local BLOSUM62 open=-11 extend=-1", "nearest_identity_definition": "局部比对一致残基数 / min(query_length, target_length)", "nearest_neighbor_stats": stats([row["nearest_identity"] for row in rows]), "training_exact_reproduction_records": exact, "training_exact_reproduction_rate": exact / len(rows), "training_sha256": sha256(training)}
    write_json(output / "summary.json", result)
    return result


def pairwise_metrics(query: Path, output: Path) -> dict:
    output.mkdir(parents=True)
    aligner = make_aligner()
    alphabet = frozenset(aligner.substitution_matrix.alphabet)
    records = read_fasta(query)
    names = [header.split()[0] for header, _ in records]
    rows = []
    for i in range(len(records)):
        for j in range(i + 1, len(records)):
            left, right = records[i][1], records[j][1]
            matches, aligned = alignment_matches(aligner, left, right, alphabet)
            identity = matches / min(len(left), len(right))
            require(0 <= identity <= 1, "两两一致度超出 [0, 1]")
            rows.append((names[i], names[j], identity, matches, aligned))
    with (output / "pairwise_identities.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["record_id_1", "record_id_2", "identity", "identical_residues", "alignment_length"])
        writer.writerows(rows)
    result = {"evaluated_records": len(records), "pair_count": len(rows), "algorithm": "Biopython PairwiseAligner local BLOSUM62 open=-11 extend=-1", "pairwise_identity_definition": "局部比对一致残基数 / min(sequence_lengths)", "pairwise_identity_stats": stats([row[2] for row in rows])}
    write_json(output / "summary.json", result)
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


def validate_output_target(path: Path, force: bool) -> None:
    if path.exists():
        if path.is_symlink() or path == Path(path.anchor):
            raise ValueError("拒绝覆盖符号链接或根目录")
        if not path.is_dir():
            raise ValueError(f"输出路径已存在且不是目录：{path}")
        if any(path.iterdir()):
            if not force:
                raise FileExistsError(f"输出目录非空：{path}")
            check_owned_entries(path, EVAL_OWNED_TOP, EVAL_OWNED_SUB)


def prepare_output(path: Path, force: bool) -> None:
    validate_output_target(path, force)
    if path.exists() and any(path.iterdir()):
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)


def atomic_replace_dir(staging: Path, target: Path, force: bool) -> None:
    validate_output_target(target, force)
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
    parser.add_argument("--query", type=Path, required=True)
    parser.add_argument("--training", type=Path, required=True)
    parser.add_argument("--hmm", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--strategy", required=True)
    parser.add_argument("--sample-size", required=True)
    parser.add_argument("--seed", required=True)
    parser.add_argument("--ngram", type=int, default=3)
    parser.add_argument("--evalue-threshold", type=float, default=1e-5)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--skip-pairwise", action="store_true")
    parser.add_argument("--skip-hmm", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    if args.ngram < 1 or args.threads < 1 or args.evalue_threshold <= 0:
        parser.error("ngram/threads 必须为正，E-value 阈值必须大于 0")
    if not args.query.is_file():
        parser.error(f"query FASTA 不存在：{args.query}")
    if not args.training.is_file():
        parser.error(f"training FASTA 不存在：{args.training}")
    if not args.skip_hmm and not args.hmm.is_file():
        parser.error(f"HMM 文件不存在：{args.hmm}")
    records = read_fasta(args.query)
    read_fasta(args.training)
    validate_output_target(args.output_dir, args.force)
    sequences = [sequence for _, sequence in records]
    non_aa20_chars: dict[str, int] = {}
    non_aa20_records = 0
    for sequence in sequences:
        extras = set(sequence) - AA20
        if extras:
            non_aa20_records += 1
            for ch in sorted(extras):
                non_aa20_chars[ch] = non_aa20_chars.get(ch, 0) + sequence.count(ch)
    grams = [sequence[i:i+args.ngram] for sequence in sequences for i in range(max(0, len(sequence) - args.ngram + 1))]
    metrics = {
        "schema_version": VERSION,
        "run_identity": {"dataset": args.dataset, "strategy": args.strategy, "sample_size": args.sample_size, "seed": args.seed},
        "query": str(args.query), "query_sha256": sha256(args.query),
        "evaluated_records": len(records), "unique_sequence_records": len(set(sequences)),
        "unique_sequence_rate": len(set(sequences)) / len(sequences),
        "duplicate_sequence_records": len(sequences) - len(set(sequences)),
        "non_aa20_records": non_aa20_records,
        "non_aa20_character_counts": dict(sorted(non_aa20_chars.items())),
        "ngram_n": args.ngram, "ngram_total": len(grams), "ngram_unique": len(set(grams)),
        "unique_ngram_rate": len(set(grams)) / len(grams) if grams else None,
        "length_stats": stats([len(sequence) for sequence in sequences]),
        "percentile_method": "线性插值，position=(n-1)*p",
    }
    args.output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{args.output_dir.name}.staging_", dir=args.output_dir.parent))
    try:
        metrics["hmm"] = {"status": "skipped"} if args.skip_hmm else hmm_metrics(args.query, args.hmm, staging / "hmm", args.evalue_threshold, args.threads)
        metrics["nearest_training"] = nearest_metrics(args.query, args.training, staging / "nearest_training")
        metrics["pairwise"] = {"status": "skipped"} if args.skip_pairwise else pairwise_metrics(args.query, staging / "pairwise")
        metrics["status"] = "partial" if args.skip_pairwise or args.skip_hmm else "complete"
        metrics["interpretation"] = "HMM 通过只表示家族匹配筛查；各指标分别描述合法性、多样性、内部重复和训练记忆，不合并为单一总分。"
        write_json(staging / "metrics.json", metrics)
        atomic_replace_dir(staging, args.output_dir, args.force)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    print(json.dumps(metrics, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, AssertionError, RuntimeError, subprocess.CalledProcessError) as exc:
        sys.exit(f"评测失败：{exc}")
