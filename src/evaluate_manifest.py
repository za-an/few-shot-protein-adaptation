"""按 CSV 清单批量运行 evaluate.py 并生成机器可读汇总。

必需列：query,training,hmm,dataset,strategy,sample_size,seed。
每批应使用独立的 --output-root；启动前预检重复编号、已有目录、已有日志与 summary.csv，
并以独占写入创建日志和汇总，禁止覆盖其他实验记录。
"""

import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

FIELDS = ["dataset", "strategy", "sample_size", "seed", "evaluated_records", "unique_sequence_records", "unique_sequence_rate", "duplicate_sequence_records", "ngram_n", "ngram_total", "ngram_unique", "unique_ngram_rate", "length_mean", "length_median", "length_min", "length_max", "hmm_pass_records", "hmm_pass_rate", "pairwise_identity_mean", "pairwise_identity_median", "pair_count", "nearest_identity_mean", "nearest_identity_median", "nearest_identity_min", "nearest_identity_max", "training_exact_reproduction_records", "training_exact_reproduction_rate", "query_sha256", "training_sha256", "hmm_sha256", "status", "run_dir"]
ALLOWED_ID_CHARS = frozenset("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-")


def plan_runs(manifest: Path, output_root: Path) -> list[tuple[str, dict[str, str], Path, Path]]:
    with manifest.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"query", "training", "hmm", "dataset", "strategy", "sample_size", "seed"}
        if not reader.fieldnames or not required <= set(reader.fieldnames):
            raise ValueError(f"清单缺少列：{sorted(required - set(reader.fieldnames or []))}")
        rows = list(reader)
    if not rows:
        raise ValueError("清单为空")

    summary_path = output_root / "summary.csv"
    if summary_path.exists():
        raise FileExistsError(f"汇总文件已存在，请使用新的 --output-root：{summary_path}")

    seen_identities: set[str] = set()
    planned: list[tuple[str, dict[str, str], Path, Path]] = []
    for index, row in enumerate(rows, 2):
        if any(not row.get(key) for key in required):
            raise ValueError(f"清单第 {index} 行存在空必填字段")
        identity = f"{row['dataset']}_{row['strategy']}_{row['sample_size']}_{row['seed']}"
        if any(char not in ALLOWED_ID_CHARS for char in identity):
            raise ValueError(f"清单第 {index} 行运行标识含非法字符：{identity}")
        if identity in seen_identities:
            raise ValueError(f"清单第 {index} 行存在重复运行标识：{identity}")
        seen_identities.add(identity)
        run_dir = output_root / identity
        log_path = output_root / f"{identity}.log"
        if run_dir.exists() and (not run_dir.is_dir() or any(run_dir.iterdir())):
            raise FileExistsError(f"目标评测目录已存在且非空，禁止覆盖：{run_dir}")
        if log_path.exists():
            raise FileExistsError(f"目标日志文件已存在，禁止覆盖：{log_path}")
        planned.append((identity, row, run_dir, log_path))
    return planned


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--ngram", type=int, default=3)
    args = parser.parse_args()

    planned = plan_runs(args.manifest, args.output_root)
    args.output_root.mkdir(parents=True, exist_ok=True)
    output_rows = []
    for index, (identity, row, run_dir, log_path) in enumerate(planned, 1):
        command = [
            sys.executable, str(Path(__file__).with_name("evaluate.py")),
            "--query", row["query"], "--training", row["training"], "--hmm", row["hmm"],
            "--output-dir", str(run_dir), "--dataset", row["dataset"], "--strategy", row["strategy"],
            "--sample-size", row["sample_size"], "--seed", row["seed"],
            "--threads", str(args.threads), "--ngram", str(args.ngram),
        ]
        print(f"[{index}/{len(planned)}] {identity}", flush=True)
        with log_path.open("x", encoding="utf-8") as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        metrics = json.loads((run_dir / "metrics.json").read_text(encoding="utf-8"))
        if metrics["status"] != "complete":
            raise ValueError(f"{identity} 未完整运行")
        result = {key: metrics["run_identity"][key] for key in ("dataset", "strategy", "sample_size", "seed")}
        result.update({key: metrics[key] for key in ("evaluated_records", "unique_sequence_records", "unique_sequence_rate", "duplicate_sequence_records", "ngram_n", "ngram_total", "ngram_unique", "unique_ngram_rate", "query_sha256", "status")})
        result.update({f"length_{key}": metrics["length_stats"][key] for key in ("mean", "median", "min", "max")})
        result.update({key: metrics["hmm"][key] for key in ("hmm_pass_records", "hmm_pass_rate", "hmm_sha256")})
        pairwise_stats = metrics["pairwise"]["pairwise_identity_stats"]
        result.update({"pairwise_identity_mean": pairwise_stats.get("mean", ""), "pairwise_identity_median": pairwise_stats.get("median", ""), "pair_count": metrics["pairwise"]["pair_count"]})
        result.update({f"nearest_identity_{key}": metrics["nearest_training"]["nearest_neighbor_stats"][key] for key in ("mean", "median", "min", "max")})
        result.update({key: metrics["nearest_training"][key] for key in ("training_exact_reproduction_records", "training_exact_reproduction_rate", "training_sha256")})
        result["run_dir"] = str(run_dir)
        output_rows.append(result)
    summary_path = args.output_root / "summary.csv"
    with summary_path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(output_rows)
    print(json.dumps({"status": "passed", "runs": len(output_rows), "summary": str(summary_path)}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        sys.exit(f"批量评测失败：{exc}")
