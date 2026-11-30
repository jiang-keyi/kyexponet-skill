# kyexponet-skill

**暴露物 × 疾病：网络毒理学 + 机器学习 可复现流水线**
**Exposure × Disease: a reproducible network-toxicology + machine-learning pipeline**

[![selftest](https://github.com/jiang-keyi/kyexponet-skill/actions/workflows/selftest.yml/badge.svg)](https://github.com/jiang-keyi/kyexponet-skill/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

---

## 简介 / Overview

本仓库提供一条**配置驱动**的"环境暴露物 → 疾病"网络毒理学 + 机器学习流水线，并以复现
*苯并[a]芘 × 食管鳞癌*（Front. Immunol. 2026, DOI [10.3389/fimmu.2026.1881352](https://doi.org/10.3389/fimmu.2026.1881352)）作为示范。

This repo provides a **config-driven** "environmental exposure → disease" network-toxicology + ML pipeline,
demonstrated by reproducing *Benzo[a]pyrene × esophageal squamous cell carcinoma*
(Front. Immunol. 2026, DOI [10.3389/fimmu.2026.1881352](https://doi.org/10.3389/fimmu.2026.1881352)).

七个阶段 / Seven stages:

1. GEO 合并 + ComBat 批次校正 + limma 差异 / GEO merge + ComBat + limma DE
2. 靶点预测（ChEMBL / SwissTargetPrediction / PharmMapper）+ PPI + 富集 / target prediction + PPI + enrichment
3. 116 组合机器学习 + nomogram / 校准 / DCA + 外部验证 / 116-combo ML + nomogram / calibration / DCA + external validation
4. TCGA 生存（Cox / KM / timeROC）+ CIBERSORT 免疫浸润 / TCGA survival + CIBERSORT
5. SHAP 可解释性 / SHAP interpretability
6. 单细胞（scanpy）/ single-cell (scanpy)
7. 分子对接（AutoDock Vina）/ molecular docking (AutoDock Vina)

全部由一个 `config.json` 驱动；换"暴露物 × 癌种"**无需改任何脚本**。
Everything is driven by one `config.json`; switching exposure × cancer requires **no script edits**.

## 安装为 agent skill / Install as an agent skill

对支持"用户技能目录"的 agent（如豆包），把仓库放到技能根目录下即可被自动发现：
For agents that discover skills from a user-skills directory (e.g. Doubao), place the repo under the skills root:

```bash
git clone https://github.com/jiang-keyi/kyexponet-skill.git "<skills-root>/.user_skills/kyexponet-skill"
# 豆包 Windows 示例 / Doubao Windows example:
#   %LOCALAPPDATA%\Doubao\User Data\Default\.doubao\agent_mode\workspace\.user_skills\kyexponet-skill
```

或下载 Release 的 `kyexponet-skill.zip` 解压到同一位置（自带参考数据，可离线跑下游）。
Or unzip the Release asset `kyexponet-skill.zip` to the same location (bundled reference data, offline downstream).

之后直接对 agent 说"用 kyexponet-skill skill 复现 / 换方向跑"即可，agent 会按 SKILL.md 自行执行。
Then just tell the agent "use the kyexponet-skill skill to reproduce / run a new direction"; it follows SKILL.md.

注意 / Note: 自带 `results/` 为已复现产物兼作跳过标记；改 `config.json` 后 `run_all.sh` 因配置指纹不符会自动全重跑，同配置想重跑用 `FORCE=1`。
Shipped `results/` double as skip-markers; changing `config.json` auto-forces a full rerun (config-fingerprint mismatch); use `FORCE=1` to rerun with the same config.

### 自助安装提示词 / Self-install prompt

平台若没有内置"从 GitHub 安装 skill"，把下面整段（或 SKILL.md §0.1 的双语版）复制给对方的 agent，让它自己装：
If the platform has no built-in "install skill from GitHub", paste this to the other agent so it installs itself:

```text
你是安装代理。请把 https://github.com/jiang-keyi/kyexponet-skill 安装为本机可用 skill：
1) 判定 skill 目录（豆包 .user_skills/；Claude Code ~/.claude/skills/；TRAE .trae/skills/；OpenClaw 其 skills 目录；未知用 ~/.agent/skills/ 并告知）。
2) git clone 到 <skills>/kyexponet-skill；无 git/网络受限则下载 Release 的 kyexponet-skill.zip 或 kyexponet-skill-lite.zip 解压到该目录。
3) 读 SKILL.md；pip install -r requirements.txt；python scripts/selftest.py 全 PASS。
4) 跑流程：bash scripts/fetch_data.sh && bash scripts/run_all.sh；换方向先 cp config_template.json config.json。
5) 报告安装路径与自检结果；不要改动仓库其它文件。
```

## 快速开始 / Quickstart

```bash
git clone https://github.com/jiang-keyi/kyexponet-skill.git && cd kyexponet-skill
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt          # 钉版 / pinned versions
bash scripts/fetch_data.sh               # 下载 GEO/TCGA/LM22/配体 / fetch inputs (docs/DATA.md)
bash scripts/run_all.sh                  # 自检 -> 7 阶段 -> provenance.json
```

`run_all.sh` 幂等（已有产物即跳过，`FORCE=1` 全重跑），并先跑 `scripts/selftest.py`
以在新机器上捕获库 API 漂移。
`run_all.sh` is idempotent (skips stages whose outputs exist; `FORCE=1` reruns all) and runs
`scripts/selftest.py` first to catch library API drift on a new machine.

### 跑你自己的方向 / Run your own direction

```bash
cp config_template.json config.json      # 改暴露物/疾病/GEO/TCGA/marker/对接靶点
bash scripts/fetch_data.sh && bash scripts/run_all.sh
```

没有要对标的论文时，候选池默认 `live`（实时数据库 ∩ DEGs），核心基因由你自己的 ML 选出。
池口径与换方向清单见 `SKILL.md` §5–6。
With no paper to match, the pool defaults to `live` (real-time databases ∩ DEGs); core genes are chosen by
your own ML. Pool semantics and the switch-direction checklist: `SKILL.md` §5–6.

## 仓库结构 / Repository layout

```
scripts/          Python 流水线 step1..step7 + config.py / selftest.py / provenance.py
scripts_r/        可选 R 镜像 (limma/sva/vegan, survival/timeROC/CIBERSORT, Seurat/SingleR)
config_template.json   复制为 config.json 即可换方向 / copy to config.json to switch direction
results/          期望输出 (csv/json/md) + figs/ 图廊，供核对 / expected outputs + figure gallery
data_reference/   小参考文件 (LM22、配体 SDF、靶点表、生存/临床) / small reference files
docs/             SKILL.md（协议）、DATA.md（数据来源与许可）/ protocol + data sources & licences
.github/workflows/selftest.yml   push 即跑的 CI 自检 / CI smoke test on push
```

大输入（TCGA 表达、合并矩阵、单细胞 RAW tar）**不入库**，由 `fetch_data.sh` 再生；见 `docs/DATA.md`。
Large inputs (TCGA expression, merged matrix, single-cell RAW tar) are **not** committed; `fetch_data.sh`
regenerates them. See `docs/DATA.md`.

## 结果图廊 / Results gallery (reproduced)

| 阶段 Stage | 图 Figure |
|---|---|
| 批次校正 / 差异 Batch / DE | `results/figs/fig2AB_pca.png`, `fig2C_volcano.png` |
| 靶点 / PPI / 富集 Targets / PPI / enrichment | `fig1B_venn_targets.png`, `fig2F_ppi.png`, `fig2H_kegg.png` |
| ML / nomogram / DCA | `fig3A_ml116_heatmap.png`, `fig3C_nomogram.png`, `fig3E_dca.png` |
| TCGA 生存 / 免疫 Survival / immune | `fig4A_km_paper12_lassocox.png`, `fig4C_immune_heatmap_paper12.png` |
| SHAP / 单细胞 / 对接 SHAP / sc / docking | `fig5A_shap_bar_paper12.png`, `fig6A_umap_paper12.png`, `fig7_docking.png` |

## 复现的诚实说明 / Reproduction honesty

数据库版本漂移导致活体靶点池与论文不同（并集 258 vs 479）。转录参考池
（`data_reference/paper_candidates_transcribed.txt`）可复现论文 12 核心基因；`live` 模式报你自己的数字。
其余已登记偏差（单细胞 8/9 类、TCGA HR 量级、PharmMapper 端点）见 `results/report.md` 与 `SKILL.md` §10。
**方向/排序一致且数值 ±10–20% 内**即视为复现成功。

Database drift makes live target pools differ from the paper (union 258 vs 479). A transcribed reference pool
(`data_reference/paper_candidates_transcribed.txt`) reproduces the paper's 12 core genes; `live` reports your
own numbers. Remaining documented deviations (single-cell 8/9 clusters, TCGA HR magnitude, PharmMapper
endpoint) are in `results/report.md` and `SKILL.md` §10. Direction/rank agreement within ±10–20% counts
as successful reproduction.

## 许可与引用 / Licence & citation

代码 MIT（`LICENSE`）。底层数据：GEO / TCGA open-access、LM22 (CIBERSORT)、ChEMBL / SwissTargetPrediction /
PubChem —— 逐源条款见 `docs/DATA.md`。被复现论文为 CC-BY，请引用：

Code: MIT (`LICENSE`). Underlying data: GEO / TCGA open-access, LM22 (CIBERSORT), ChEMBL /
SwissTargetPrediction / PubChem — per-source terms in `docs/DATA.md`. The reproduced article is CC-BY; cite:

```
Front. Immunol. 2026;17:1881352. doi:10.3389/fimmu.2026.1881352
```

使用本流水线请同时引用本仓库（见 `CITATION.cff`）。
If you use this pipeline, also cite this repository (see `CITATION.cff`).