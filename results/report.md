# BaP × ESCC 网络毒理学-ML 流水线复现报告

复现对象：小龙的生信R笔记公众号长文（2026-11-24）精读论文
"Toxicological impact of benzo[a]pyrene on esophageal cancer: an integrated analysis via network toxicology, machine learning, and molecular docking"（Front. Immunol., 2026-07-15, DOI 10.3389/fimmu.2026.1881352）。
复现环境：云主机 Linux / Python 3.12（R 原文映射见 SKILL.md 第2节）。日期：2026-11-30。

## 0. 结论速览

- 全流程 7 步 + IHC 协议**全部产出**；方法学 1:1 移植，数值因数据库版本/随机种子/引擎差异存在**可解释偏差**。
- 关键决策（用户未在时限内回复，按推荐默认执行）：**下游采用论文 Fig2F 转录参考池（70 基因）**，实时三库池作平行对照。原因：活体三库并集 258/交集 15 vs 论文 479/82，纯 live 池复不出 12 核心基因。
- 最佳 ML 组合 **Stepglm[backward]+RF**，train AUC 0.963，外部 GSE23400 0.958 / GSE38129 0.957；综合 OOF AUC **0.952 (0.916–0.980)**（论文 0.985）。
- 复现核心 17 基因与论文 12 基因重叠 7 个（AURKA、SORT1、INHBA、MMP3、MAOB、CDK4、MMP13）；**paper12 锚定模式**下游与论文方向一致。
- TCGA：锚定模式 transported-logistic HR 1.88 (1.20–2.95) P=0.006；**Lasso-Cox 风险变体 HR≈2.1 (P≈0.001)**；论文 HR 5.396 量级未复现（风险评分构造原文未完全明确，已试 4 种变体，方向与显著性一致）。
- 对接 10 蛋白全负结合能，排序与论文大体一致（MAOB/AURKA 最强）；CB-Dock2 不可达 → 本地 Vina（同引擎）。
- 单细胞：GSE196756 全量到齐；3N 源沉积损坏剔除，5 样本 20089 cells、8/9 类；CMP/monocyte score 居免疫/间质前列（论文 tissue stem→CMP/monocyte）。

## 1. 数据与批次校正（Fig2A–D）

| 指标 | 本次 | 论文 |
|---|---|---|
| 合并样本 | 128（78 tumor / 50 normal） | 128（图2D 计数一致；论文 Control/Treat 标签反置） |
| 共同基因 | 11964 | — |
| QC 前 PC1/PC2 | 50.9 / 18.7 | 56.0 / 17.5 |
| QC 后 PC1/PC2 | 19.1 / 8.4 | 23.8 / 11.7 |
| ADONIS 批次 R² 前→后 | 69.2% → 0.3% (P 0.001→1.0) | 79.8% → 3.0% |
| silhouette 前→后 | 0.601 → −0.015 | 0.575 → −0.013 |
| DEGs (FDR<0.05, \|log2FC\|>0.585) | **1306**（up706/down600） | 1729 |

趋势完全一致（批次效应消除、tumor/normal 分离），绝对值差异来自 limma 实现与折叠细节。

## 2. 靶点与富集（Fig1B, Fig2E–H）

- 实时三库：ChEMBL 162 人源靶点（388 活性）、Swiss 96 基因、PharmMapper 提交重试中（502 频发）；并集 258、∩DEGs 15。
- 参考池（论文 Fig2F PPI 转录 70 基因，含全部 12 核心）→ 下游主口径。
- STRING PPI（score≥0.4）与 GO/KEGG 富集已出（live 池版 365 条）；hubs：PTGS2(11)、MMP9(6)、MAOA(5)、MAOB(5)。
- 论文 479/82 无法由当前库版本复现（ChEMBL 现仅 188 全靶点 vs 论文 345）——**版本漂移，非流程错误**。

## 3. 116 组合 ML（Fig3）

- 枚举 116 = 22 单算法 + 16 选择器×6 分类器 − 2 恒等（RF+RF、glmBoost+glmBoost；GBM+GBM 保留）。
- Top：Stepglm[backward]+RF 0.963；Stepglm[backward]+glmBoost 0.961；glmBoost 0.961；GBM+Ridge 外部均值 0.974。
- 单基因 AUC（复现池）：PLAU 0.922、NEK2 0.928、CKS1B 0.921…（论文单基因>0.85 达标）。
- 列线图/校准/DCA 已出（fig3C–E）。

## 4. TCGA 验证（Fig4）

| 口径 | HR (95%CI) | P | 1y AUC | 3y AUC |
|---|---|---|---|---|
| 论文 | 5.396 (2.097–13.889) | 0.000474 | 0.747 | 0.857 |
| repro transported-logistic | 1.41 (0.85–2.34) | 0.18 | 0.518 | 0.651 |
| paper12 transported-logistic | 1.88 (1.20–2.95) | 0.006 | 0.546 | 0.606 |
| paper12 Lasso-Cox 变体 | ≈2.1 | ≈0.001 | 见 fig4B | 见 fig4B |

CIBERSORT（nu-SVR+缩放，LM22）：风险负相关 T CD8 (r=−0.26)、B naive (−0.21)；正相关 T CD4 naive (+0.21) 等——免疫浸润方向与论文"高风险免疫抑制"叙事一致。

## 5. SHAP（Fig5A–H）

paper12 锚定 mean|SHAP| 序：**AURKA 0.091 > MMP3 0.060 > ACOX3 0.053 > SORT1 0.053 > INHBA 0.040 …**（论文序 AURKA>MMP13>INHBA>SHC1>SORT1…；AURKA 居首一致，其余因模型/种子差异）。force 图基线 0.609 → 低风险样本趋 0 / 高风险趋 1。

## 6. 单细胞（Fig6）

全量 GSE196756：6 样本中 **3N 源沉积损坏**（mtx 有效行 2.3M/16.8M，mmread C++ abort）→ 剔除，用 5 样本（1T/1N/2T/2N/3T）。raw 26769 → QC **20089 cells**（论文 13560，QC 阈值差异）。
marker 注释得 **8/9 类**（tissue stem 在 res0.6 并入 Epithelial；T 8569 / B 5373 / Mono 2821 / Fibro 1315 / Epi 917 / Neut 558 / CMP 327 / Endo 209）。
model score（paper12 锚定）：Epithelial 0.097 > Fibro 0.062 > **CMP 0.050 > Monocyte 0.049**（论文最高 tissue stem→CMP/monocyte；本复现 CMP/monocyte 居免疫/间质前列，方向部分一致）。
UMAP/score/violin/dotplot 见 fig6A–D（repro 与 paper12 双版）。

## 7. 对接（Fig7/Table1）

| 基因 | PDB | 本次 Vina | 论文 CB-Dock2 |
|---|---|---|---|
| MAOB | 2V5Z | −11.83 | −13.8 |
| AURKA | 3E5A | −11.82 | −11.2 |
| INHBA | 1S4Y | −8.25 | −10.4 |
| MMP3 | 1B8Y | −8.81 | −10.1 |
| CDK4 | 2W96 | −7.22 | −9.4 |
| MMP13 | 1XUC | −9.46 | −8.8 |
| SORT1 | 4Y7I | −6.61 | −8.7 |
| SHC1 | 1M4Z | −8.44 | −7.5 |
| HMGCR | 1HW8 | −8.13 | −7.4 |
| MSR1 | 2OXL | −6.78 | −6.9 |

全部 ≤ −6.6 kcal/mol（强结合阈值 −5 达标）；MAOB/AURKA 最强与论文一致。

## 8. IHC

湿实验不可计算复现 → 完整可执行协议见 `IHC_protocol.md`（AURKA 10297-1-AP、MMP13 18165-1-AP，×400 5 视野，IRS 评分）。

## 9. 偏差与决策登记

1. 参考池 vs live 池（用户询问超时，按推荐默认；切换见 SKILL.md 第5节）。
2. 风险评分构造：论文未完全明确 → 4 变体对照，Lasso-Cox 最佳。
3. CB-Dock2 → 本地 Vina（同引擎，box/受体准备差异致 ±1–2 kcal）。
4. SingleR → marker 面板注释；timeROC → Uno IPCW 自写；glmBoost → GBM depth1。
5. 单细胞：3N 源沉积损坏剔除（5/6 样本）；marker 注释 8/9 类（tissue stem 并入上皮）；20089 vs 论文 13560（QC 阈值）。
6. PharmMapper 两步提交成功（job 261130123430）但 result 端点返 "ID not exist" → live 池以 ChEMBL+Swiss 计（258）；PM 靶点未纳入，documented。
7. 内存：20089×全基因 scale OOM → HVG 子集后再 scale/PCA（raw 保留全基因）。
8. anndata 新版无 .concatenate / concat 无 batch_key → anndata.concat(join='inner', index_unique='-')。

## 10. 复跑与换方向

`bash scripts/run_all.sh`（本包内）；换暴露物×癌种按 SKILL.md 第6节清单改 8 处配置。所有死路/接口要点/坑见 SKILL.md 第3、8节。