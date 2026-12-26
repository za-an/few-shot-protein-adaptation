# HMMER 与序列级评测说明

## 适用范围

用于自然序列对照、未适配基线和各适配策略的生成 FASTA。HMM 命中仅表示家族匹配筛查，不代表功能验证。不得将自然序列对照写成模型生成结果。

## 输入约定

- `query`：待评测 FASTA，保留所有生成记录，包括重复序列；每条标题的首个空白前 ID 必须唯一，例如 `sample_000001`。
- `training`：与该条件严格对应的训练 FASTA，不能混用不同样本规模或数据版本。
- `hmm`：PF00512 或 PF00741 对应 `.hmm.gz`。
- 每个条件注明 `dataset / strategy / sample_size / seed`。
- 原始生成文件不覆盖；所有评测写入新的结果目录。

## 单条件运行

激活已安装 `src/requirements.txt` 依赖的 Python 环境后运行：

```sh
python src/evaluate.py \
  --query path/to/generated.fasta \
  --training data/work/gv_v1/gvpa_split/train.fasta \
  --hmm data/pfam/PF00741.hmm.gz \
  --output-dir results/evaluation_v1/GvpA_lora_100_1 \
  --dataset GvpA --strategy lora --sample-size 100 --seed 1
```

PF00512 使用 `data/pfam/PF00512.hmm.gz` 和相应固定训练文件。

## 批量运行

清单格式见 `src/examples/natural_evaluation_manifest.csv`。新增团队生成结果时，复制清单并逐行填写：

```csv
query,training,hmm,dataset,strategy,sample_size,seed
path/to/generated.fasta,path/to/train.fasta,data/pfam/PF00741.hmm.gz,GvpA,lora,100,1
```

运行：

```sh
python src/evaluate_manifest.py \
  --manifest path/to/manifest.csv \
  --output-root results/evaluation_v1
```

每行生成独立明细和日志，`summary.csv` 汇总所有条件。启动前会先校验整张清单是否存在重复运行标识，以及目标目录、日志文件和 `summary.csv` 是否已存在；日志与汇总均采用独占写入，避免覆盖或截断已有实验记录（每批请使用新的 `--output-root`）。

## 指标口径

| 指标 | 定义 |
| --- | --- |
| HMM 通过率 | 全序列 E-value < 1e-5 的记录数 / 全部 query 记录数；无命中保留并计为未通过 |
| 唯一序列比例 | 不同完整序列数 / 全部 query 记录数 |
| unique n-gram 比例 | 不同 n-gram 数 / 全部 n-gram 出现次数；默认 n=3，短于 n 的序列不贡献 n-gram |
| 平均两两一致度 | 所有无序序列对的局部一致度均值；单条输入无序列对，该值留空 |
| 训练集最近邻一致度 | 每条 query 对全部训练序列的局部比对，取最大一致度；同分取训练 FASTA 第一条 |
| 训练集精确复现率 | 完整序列在训练集中出现的记录数 / 全部 query 记录数，独立于局部比对计算 |
| 长度分布 | count、mean、median、min、max、Q25、Q75；四分位使用线性插值 |

一致度统一采用 Biopython `PairwiseAligner`：局部比对、BLOSUM62、open gap=-11、extend gap=-1，取第一条最优比对。分子为比对中的完全一致残基数，分母为两条序列的较短长度。若生成序列包含 BLOSUM62 字母表之外的残基字符（如 `U`/`O`/`J`），比对打分时将其临时映射为 `X` 以避免程序报错，一致残基数仍按原始字符统计，并在 `metrics.json` 中显式记录 `non_aa20_records` 与 `non_aa20_character_counts`。该定义与本项目 MMseqs2 聚类的序列相似度阈值不是同一口径，不能混用。

## 产物与验证

每个条件包含：

- `metrics.json`：全部派生指标和运行身份；
- `hmm/per_sequence.csv`：逐条命中、E-value 和通过状态，包括无命中；
- `nearest_training/per_sequence.csv`：逐条最近邻、长度、一致残基和精确复现；
- `pairwise/pairwise_identities.csv`：全部无序序列对；
- HMMER 命令、日志、结果 tblout。

```sh
python -m unittest discover -s tests -p 'test_*.py' -v
python3 src/verify_gv.py
python3 src/verify_pfam.py
```

已完成的自然序列对照汇总在 `results/evaluation_v1/summary.csv`。多个模型条件尚未提供，因此多种子均值、置信区间和配对检验不属于本脚本虚构补全的内容。

## 当前实测

2026-12-23 对 GvpA 固定划分的 validation 和 test 相对同一 train 评测：

- validation：38 条，HMM 通过 38/38，唯一序列 38/38，训练集精确复现 0/38，平均两两一致度 0.7046912635，最近邻均值 0.8432159169。
- test：74 条，HMM 通过 74/74，唯一序列 74/74，训练集精确复现 0/74，平均两两一致度 0.7909845683，最近邻均值 0.8987413829。

以上为自然序列参考，不是候选生成分数，不证明模型适配策略有效。
