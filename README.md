# exposure-x-disease-nets-tox

**暴露物 × 疾病：网络毒理学 + 机器学习 可复现流水线**
**Exposure × Disease: a reproducible network-toxicology + machine-learning pipeline**

[![selftest](https://github.com/jiang-keyi/exposure-x-disease-nets-tox/actions/workflows/selftest.yml/badge.svg)](https://github.com/jiang-keyi/exposure-x-disease-nets-tox/actions)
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

## 快速开始 / Quickstart

```bash
git clone https://github.com/jiang-keyi/exposure-x-disease-nets-tox.git && cd exposure-x-disease-nets-tox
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
池口径与换方向清单见 `docs/SKILL.md` §5–6。
With no paper to match, the pool defaults to `live` (real-time databases ∩ DEGs); core genes are chosen by
your own ML. Pool semantics and the switch-direction checklist: `docs/SKILL.md` §5–6.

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
其余已登记偏差（单细胞 8/9 类、TCGA HR 量级、PharmMapper 端点）见 `results/report.md` 与 `docs/SKILL.md` §10。
**方向/排序一致且数值 ±10–20% 内**即视为复现成功。

Database drift makes live target pools differ from the paper (union 258 vs 479). A transcribed reference pool
(`data_reference/paper_candidates_transcribed.txt`) reproduces the paper's 12 core genes; `live` reports your
own numbers. Remaining documented deviations (single-cell 8/9 clusters, TCGA HR magnitude, PharmMapper
endpoint) are in `results/report.md` and `docs/SKILL.md` §10. Direction/rank agreement within ±10–20% counts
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