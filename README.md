# 少样本蛋白家族的生成模型适配策略

**Bioinformatics 课程项目 · G02-GVD01**

当一个蛋白家族只有几百条可用序列时，模型生成的序列能否符合家族特征、彼此有差异，同时又区别于训练样本？

本项目围绕 ProtGPT2 比较不同适配策略，关注家族合法性、多样性和新颖性之间的权衡。我们将分别报告受控基准与真实少样本场景的结果。

例如，一批生成序列可能彼此都不同，却每一条都能在训练集中找到原样记录。因此，我们会分别考察生成结果之间的重复和对训练样本的复现。

## 项目进度

已完成课程项目计划书和初步数据核验。主分支已收录数据校验、评测程序和回归测试，输出保护与故障恢复说明见[模块文档](src/README.md#输出保护与故障恢复)。

## 同步数据和模型

组员首次使用时，准备 Python 3.9 或更高版本和约 7 GB 可用空间。无需安装额外依赖或 Git LFS。已有仓库的组员在项目根目录执行 `git pull --ff-only` 后，运行下面的最后一行即可。

```sh
git clone https://github.com/za-an/few-shot-protein-adaptation.git
cd few-shot-protein-adaptation
python scripts/sync_resources.py
```

脚本从 [GitHub Release resources-v1](https://github.com/za-an/few-shot-protein-adaptation/releases/tag/resources-v1) 下载约 3.22 GB，自动合并分卷、解压，并按[版本清单](scripts/resources-v1.json)校验 SHA-256。网络中断后重新执行同一命令即可继续，已校验的分卷会保留。若同名文件内容不同，脚本会暂停并保留原件。

| 公开资源与原始来源 | 下载量 | 本地目录 |
| --- | ---: | --- |
| [ProtGPT2](https://huggingface.co/nferruz/ProtGPT2/tree/ff981fc96771d6f6d3b6453f94772d3cb6c7b90b) | 3.14 GB，12 卷 | `models/ProtGPT2/` |
| [ESM-2 8M](https://huggingface.co/biohub/esm2_t6_8M_UR50D/tree/c731040fcd8d73dceaa04b0a8e6329b345b0f5df) | 20 MB | `models/esm2_t6_8M_UR50D/` |
| Pfam [PF00512.33](https://www.ebi.ac.uk/interpro/entry/pfam/PF00512/) 和 [PF00741.25](https://www.ebi.ac.uk/interpro/entry/pfam/PF00741/) | 65 MB | `data/pfam/` |

**课程 GV 数据仍从课程网盘获取。** 在本地保留 `data/gv.zip`，解压后的课程数据目录为 `data/gv/design/data/`。公开附件和同步脚本均不包含课程原包、提取码或往届材料。

### 按需下载与校验

| 操作 | 在项目根目录执行 |
| --- | --- |
| 仅获取 Pfam 和 ESM-2 | `python scripts/sync_resources.py --only pfam esm2` |
| 仅获取 ProtGPT2 | `python scripts/sync_resources.py --only protgpt2` |
| 离线校验 23 个原始文件 | `python scripts/sync_resources.py --verify` |
| 从本地附件目录安装 | `python scripts/sync_resources.py --from-dir "附件目录路径"` |

手动下载时，把 Release 的 `pfam.zip`、`esm2.zip` 和 `protgpt2.zip.001` 至 `.012` 放在同一目录，保留原文件名。可用 `--only` 指定已下载的资源。GitHub 自动生成的 Source code 压缩包只包含仓库文件。

### 来源与许可

每个资源包附带 `DISTRIBUTION.txt`。ProtGPT2 的[仓库许可文件](https://huggingface.co/nferruz/ProtGPT2/blob/ff981fc96771d6f6d3b6453f94772d3cb6c7b90b/LICENSE)为 MIT，模型卡标注 Apache-2.0，包内保留了两份许可文本。ESM-2 附有[原项目的 MIT 许可](https://github.com/Biohub/esm-archive/blob/main/LICENSE)。[Pfam](https://pfam-docs.readthedocs.io/en/latest/pfam.html) 数据按 CC0 发布，InterPro 元数据中的第三方内容保留其原有许可及署名。

## 目录约定

| 路径 | 用途 | 版本管理 |
| --- | --- | --- |
| `src/` | 小组编写的源代码、依赖清单与运行说明 | 随开发提交 |
| `data/gv/`、`data/gv.zip` | 课程数据 | 课程网盘获取，仅在本地保存 |
| `models/`、`data/pfam/` | 公开模型及补充数据 | 从 Release 同步，Git 忽略本地副本 |
| `scripts/` | 资源同步脚本与版本清单 | 随仓库更新 |
| `packages/` | 离线安装包 | 仅保存在本地 |
| `results/` | 数据核验记录、运行日志与实验输出 | 仅保存在本地 |
| `output/`、`outputs/` | 计划书、进度表等课程交付材料 | 仅保存在本地 |
| `tmp/` | 文档草稿、渲染文件与临时缓存 | 仅保存在本地 |

## 小组协作

在项目根目录创建个人分支，例如 `git switch -c docs/update-readme`。

提交前用 `git status --short` 查看变更，按文件暂存，再用 `git diff --cached` 核对将要公开的内容。推送个人分支后，向 `main` 发起 Pull Request，邀请一名组员复核。

仓库公开可见。请勿提交课程网盘链接和提取码、个人信息、访问凭据或未经授权的第三方资料。
