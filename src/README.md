# G02-GVD01 数据处理、校验与评估代码说明（`src/`）

## 环境与依赖

在 Linux / WSL2 的项目根目录激活已安装依赖的 Python 虚拟环境后执行：

```sh
cd few-shot-protein-adaptation
source <venv>/bin/activate
```

- 依赖清单见 [`src/requirements.txt`](requirements.txt)（完整本地环境快照见 `results/env/requirements-freeze.txt`）。
- 数据预处理与独立复核脚本（`pfam.py`、`verify_pfam.py`、`gv.py`、`verify_gv.py`）仅使用 Python 标准库（聚类步骤调用系统 `mmseqs`）。
- 统一评测脚本（`evaluate.py`、`evaluate_manifest.py`）依赖 `biopython==1.89` 与系统工具 `HMMER 3.3.2`（`hmmpress`、`hmmsearch`）。

## 模块清单

| 文件 | 用途 | 主要输入 | 主要输出 |
| --- | --- | --- | --- |
| `src/pfam.py` | PF00512 Stockholm 预处理、MMseqs2 聚类、按簇固定划分与嵌套训练子集生成 | `data/pfam/PF00512.full.sto` | `data/work/pf00512_v1/` |
| `src/verify_pfam.py` | 从原始 Stockholm、MMseqs2 TSV 与最终文件独立复核 PF00512 全量产物 | `data/pfam/PF00512.full.sto`, `data/work/pf00512_v1/` | `data/work/pf00512_v1/split/independent_verification.json` |
| `src/gv.py` | GV `design/data/` 全量校验（16 FASTA + 15 A3M）与 GvpA 聚类按簇固定划分 | `data/gv/design/data/` | `data/work/gv_v1/` |
| `src/verify_gv.py` | 独立复核 GV 全量校验、A3M 记录、GvpA 聚类划分及 `data/gv.zip` 119 文件一致性 | `data/gv/design/data/`, `data/work/gv_v1/`, `data/gv.zip` | `data/work/gv_v1/independent_verification.json` |
| `src/evaluate.py` | 单条件统一评测（HMM 合法性、唯一序列率、unique n-gram、长度分布、两两一致度、训练最近邻与精确复现率） | 待评测 FASTA、对应训练 FASTA、`.hmm.gz` | 指定输出目录下的 `metrics.json` 及逐条明细 |
| `src/evaluate_manifest.py` | 按 CSV 清单批量运行 `evaluate.py` 并生成机器可读 `summary.csv` | 清单 CSV（示例见 `src/examples/`） | `--output-root` 下各条件目录与 `summary.csv` |
| `src/evaluation.md` | HMMER 与序列级评测口径、输入约定与批量运行说明 | — | — |
| `src/requirements.txt` | `src/` 数据与评估模块依赖说明 | — | — |

---

## 一、PF00512 全量预处理、聚类与固定划分

### 一键运行

```sh
python3 src/pfam.py \
  --input data/pfam/PF00512.full.sto \
  --output-dir data/work/pf00512_v1 \
  --min-seq-id 0.5 --coverage 0.8 --cov-mode 0 \
  --cluster-mode 0 --seed 42 --threads 8
```

### 输出保护与故障恢复

默认保留非空目录。使用 `--force` 时，程序检查已有文件的名称和类型。遇到同名目录、链接、无法识别的文件或仍含内容的 `work/` 时会停止覆盖，原件留在原处。

- 局部更新会保留上一版目录、清单和关联的审计记录，直到新版 `manifest.json` 写入成功。写入异常或可捕获的中断会触发回滚。复用已有结果时，清单沿用原有参数，缺少历史记录时该字段为 `null`。
- 同一输出目录的更新和复核互斥。如果进程被强制终止或回滚受阻，同级目录 `.<输出目录名>.updating/` 可能保留。请先确认相关进程已退出，备份现场，核对其中的 `previous/`、清单和审计记录是否属于同一版。确认恢复完成后再移走遗留的恢复目录。
- 重新复核时，旧的通过报告会移到同级的 `.<输出目录名>.audit-history/`。更新使原报告失效，只有新一轮复核成功才会在当前报告位置写入通过记录。

### 口径

1. **预处理**：逐行解析 Stockholm，校验 SQ 声明、唯一 ID、坐标、430 列比对长度、结束标记和输入 SHA-256。删除插入列 `.` 和 gap `-`，字母转大写。
2. **异常记录**：空序列或含 AA20 以外字符的记录保留在 `records.tsv` 和 `all_records.tsv`，标记为 `excluded`，不进入聚类或训练文件。
3. **完全重复**：首次出现的有效记录作为代表；后续完全重复保留原始 ID，继承代表的簇、划分和训练子集标记。唯一序列 FASTA 不含重复。
4. **聚类**：MMseqs2 `easy-cluster`，`--min-seq-id 0.5 -c 0.8 --cov-mode 0 --cluster-mode 0 --single-step-clustering 1`。这是本项目第一版固定参数，不声称是生物学最优参数。
5. **划分**：对簇代表 ID 排序并编号，使用 `seed=42` 随机打乱簇；按簇数将 `floor(10%)` 分给 validation、`floor(10%)` 分给 test，其余为 train。目标比例按簇数近似，实际序列比例由簇大小决定。
6. **训练子集**：训练集唯一序列按 ID 排序，以 `seed+1=43` 随机打乱，截取 100、1,000、10,000 条前缀。输出文件按 ID 排序，保证 `100 ⊂ 1000 ⊂ 10000 ⊂ train_all`。`train_subset_size` 列出所属的全部子集，例如 `100;1000;10000`。
7. **泄漏边界**：保证 MMseqs2 输出的簇不跨集合，完全重复不跨集合。MMseqs2 聚类不保证任意跨簇序列对的相似度都低于阈值，报告不得作此扩大解释。

### 输出结构

```text
data/work/pf00512_v1/
├── manifest.json
├── preprocess/
│   ├── records.tsv
│   ├── unique.fasta
│   └── preprocess_summary.json
├── cluster/
│   ├── command.json
│   ├── mmseqs.log
│   ├── clusters_cluster.tsv
│   ├── clusters_rep_seq.fasta
│   └── clusters_all_seqs.fasta
└── split/
    ├── clusters.tsv
    ├── unique_splits.tsv
    ├── all_records.tsv
    ├── train.fasta
    ├── validation.fasta
    ├── test.fasta
    ├── train_all.fasta
    ├── train_100.fasta
    ├── train_1000.fasta
    ├── train_10000.fasta
    ├── split_summary.json
    ├── verification.json
    └── independent_verification.json
```

仅修改划分逻辑时，可复用已经校验的预处理与聚类结果：

```sh
python3 src/pfam.py --split-only --force
python3 src/verify_pfam.py
```

---

## 二、GV 全量数据校验与 GvpA 固定划分

### 一键运行

```sh
python3 src/gv.py \
  --input-dir data/gv/design/data \
  --output-dir data/work/gv_v1 \
  --min-seq-id 0.5 --coverage 0.8 --cov-mode 0 \
  --cluster-mode 0 --seed 42 --threads 8

python3 src/verify_gv.py
```

若仅需重建 `validation/` 而不改动已固定的 `gvpa_split/`，可执行：

```sh
python3 src/gv.py --validation-only --force
python3 src/verify_gv.py
```

### 口径与实测结果

- 校验 `data/gv/design/data/` 下 16 份 FASTA 和 15 份 A3M；`natural_gvp.fasta` 与 `GvpA.fasta` 字节一致，作为别名只计一次。
- 15 个亚基类别共 23,589 条记录（含别名则为 24,445 条）；空标题 0、空序列 0、文件内重复 ID 0。
- 文件内完全重复 5,776 条；跨类别合并后 15,793 条唯一序列（1,566 个跨类别重复序列组）。
- 25 条记录含模糊字符（`X` 共 89 个、`B` 共 1 个），均保留并标记在 `validation/all_records.csv`；`GvpA.fasta` 含 0 条模糊记录。
- GvpA 有 37 条记录与其他类别序列完全相同，其中 30 条与 GvpJ 共享记录号；逐条列表保存在 `validation/gvpa_cross_family_duplicates.csv`。
- GvpA（856 条唯一序列）采用与 PF00512 v1 相同的 MMseqs2 参数和 `seed=42` 聚类为 53 个簇；train/validation/test 分别为 744/38/74 条（86.9159%/4.4393%/8.6449%，由整簇大小决定）。
- 当 `data/gv.zip` 存在时，`src/verify_gv.py` 自动核对压缩包 CRC、SHA-256 以及 `design/` 下 119 个文件的逐项 SHA-256 一致性，并记录全部 19 个工作目录产物的 SHA-256。

---

## 三、HMMER 与序列级统一评测

详细指标定义、输入格式与命令见 [`src/evaluation.md`](evaluation.md)。

- 批量运行示例清单：`src/examples/natural_evaluation_manifest.csv`（已完成自然序列对照）、`src/examples/generated_evaluation_manifest.example.csv`（模型生成结果模板）。
- 合法性口径：对应 Pfam HMM 的全序列 `E-value < 1e-5` 通过率（仅代表家族匹配筛查，不代表功能验证）。

---

## 四、测试与全量验收

```sh
python -m unittest discover -s tests -p 'test_*.py' -v
python3 scripts/sync_resources.py --only pfam --verify
python3 src/verify_pfam.py
python3 src/verify_gv.py
```

### 2026-12-23 / 2026-12-25 实测摘要

- **PF00512 v1**：输入 461,978 条；有效 461,926 条；唯一序列 372,092 条；完全重复 89,834 条；含 `X` 排除 52 条；聚类 29,948 簇；train/validation/test 唯一序列 297,677/37,872/36,543（80.0009%/10.1781%/9.8210%）；嵌套子集 100/1,000/10,000 及全训练集均通过独立逐条审计；PF00512 HMMER 在天然 `train_100`、`validation`、`test` 上全序列 `E-value < 1e-5` 通过率均为 100%。
- **GvpA v1**：15 类别 23,589 条记录与 15 份 A3M 校验通过；`data/gv.zip` CRC 及 `design/` 119 文件逐项核对一致；GvpA 856 条聚类 53 簇，train/validation/test 为 744/38/74；天然 `validation`/`test` 对 `PF00741.hmm.gz` 统一评测完成。
- **单元测试**：`tests/test_pfam.py`、`tests/test_gv.py`、`tests/test_evaluate.py` 共 23 项测试在 WSL2（普通模式与 `python -O`）全部通过，`tests/test_pfam.py`（10 项）与 `tests/test_gv.py`（5 项）在原生 Windows（普通模式与 `python -O`）亦全部通过。
