---
name: kyexponet-skill
description: 可移植复现“暴露物×疾病×机器学习组合拳”流水线（网络毒理学+转录组差异+批次校正+116组合ML+TCGA生存+CIBERSORT+SHAP+单细胞+分子对接+IHC协议）。默认方向 BaP×食管癌ESCC（Front. Immunol. 2026, DOI 10.3389/fimmu.2026.1881352）；换任意暴露物(SMILES)×癌种(GEO/TCGA)按第6节清单改配置即可复现。用户要求复现该类论文流程、或换方向重跑时使用。
---

# kyexponet-skill：暴露物×疾病 网络毒理学-ML 流水线 Skill

安装为 agent skill：把本仓库克隆/解压到该 agent 的用户技能目录，使 `<skills根>/kyexponet-skill/SKILL.md` 存在（豆包为 `.../agent_mode/workspace/.user_skills/kyexponet-skill/`），agent 即自动发现；或直接对 agent 说”从 https://github.com/jiang-keyi/kyexponet-skill 安装 skill 到用户技能目录”。

### 0.1 自助安装提示词（平台无内置”从 GitHub 安装”时，把下面整段复制给任意 agent）

```text
你是安装代理。请把 https://github.com/jiang-keyi/kyexponet-skill 安装为本机可用 skill，步骤：
1) 判定本机 skill 目录：豆包=<workspace>/.user_skills/；Claude Code=~/.claude/skills/；TRAE=.trae/skills/；
   OpenClaw=其 skills 目录；飞书伙伴=其技能目录；未知则用 ~/.agent/skills/ 并明确告知用户该路径。
2) git clone https://github.com/jiang-keyi/kyexponet-skill.git <skills>/kyexponet-skill；
   无 git/网络受限时改下载 Release 资产 kyexponet-skill.zip（或轻量版 kyexponet-skill-lite.zip）解压到 <skills>/kyexponet-skill。
3) 读 <skills>/kyexponet-skill/SKILL.md；python -m pip install -r requirements.txt；python scripts/selftest.py 须全 PASS。
4) 需跑流程时：bash scripts/fetch_data.sh && bash scripts/run_all.sh；换方向先 cp config_template.json config.json 改值。
5) 向用户报告安装路径、自检结果与跑法；除安装外不要改动仓库文件。
```

```text
You are an install agent. Install https://github.com/jiang-keyi/kyexponet-skill as a local skill:
1) Detect the skills dir: Doubao=<workspace>/.user_skills/; Claude Code=~/.claude/skills/; TRAE=.trae/skills/;
   OpenClaw=its skills dir; Feishu partner=its skills dir; unknown => ~/.agent/skills/ and tell the user.
2) git clone the repo into <skills>/kyexponet-skill; if git/network unavailable, download Release asset
   kyexponet-skill.zip (or kyexponet-skill-lite.zip) and unzip to <skills>/kyexponet-skill.
3) Read SKILL.md; pip install -r requirements.txt; python scripts/selftest.py must all PASS.
4) To run: bash scripts/fetch_data.sh && bash scripts/run_all.sh; for a new direction cp config_template.json config.json first.
5) Report install path, selftest result and how to run; do not modify repo files beyond installing.
```

一句话用法：解压 → `pip install -r requirements.txt` → 按第3节备数据（或跑 `scripts/fetch_data.sh`）→ `bash scripts/run_all.sh` → 读 `results/` 与 `results/figs/` → 换方向按第6节改配置。

所有脚本路径自适应：`BASE = 环境变量 PIPE_BASE 或 脚本所在目录的上一级`。把本包解压到任意目录、设 `PIPE_BASE` 为该目录（含 `data/`、`results/`、`scripts/`）即可在另一台机器/另一个 agent 上运行。

数据准备二选一：
- 完整重跑：`bash scripts/fetch_data.sh` 填充 `data/`（GEO/平台/TCGA/LM22/PubChem/ChEMBL/Swiss/PM/单细胞）。
- 仅下游重跑：把 `data_reference/*` 拷入 `data/`（已含 TCGA、LM22、merged_corrected.pkl、SDF、ChEMBL/Swiss 靶点、参考池），可直接跑 step3–7。

## 1. 流程总览（论文 Fig1–7 对应）

| 步 | 内容 | 脚本 | 论文图 | R 原文实现 | 本包 Python 实现 |
|---|---|---|---|---|---|
| 0 | GEO 矩阵解析+分组 | parse_geo.py | Fig2D | GEOquery | 自写解析 |
| 1 | 探针→基因(max-mean折叠)、三套合并、ComBat 批次校正、QC(PCA/ADONIS/silhouette)、limma 差异 | step1_merge_de.py | Fig2A–D | limma + sva::ComBat + vegan::adonis | mini-limma(eBayes+BH) + pycombat + 自写 PERMANOVA |
| 2 | 三库靶点(ChEMBL/Swiss/PharmMapper)∩DEGs、STRING PPI、GO/KEGG 富集 | step2_targets_ppi_enrich.py | Fig1B, Fig2E–H | clusterProfiler + STRINGdb | gseapy enrichr + STRING API |
| 3 | 116 组合 ML、AUC 热图、最佳模型、单基因 AUC、综合 ROC+CI、列线图、校准、DCA、外部验证 | step3_ml116.py | Fig3 | glmnet/mboost/randomForest/xgboost/e1071/MASS/plsRglm + RunEval | sklearn/xgboost/statsmodels 映射（见2节） |
| 4 | TCGA 风险评分、surv_cutpoint、KM、Cox、1/3年 timeROC+CI、CIBERSORT 免疫浸润 | step4_tcga.py | Fig4 | survival/survminer/timeROC/CIBERSORT | lifelines + Uno IPCW 自写 + NuSVR |
| 5 | SHAP bar/beeswarm/dependence/force | step5_shap.py | Fig5A–H | shap(R) | shap TreeExplainer |
| 6 | 单细胞 QC→HVG→PCA→UMAP→leiden→9类 marker 注释→signature model score | step6_scanpy.py | Fig6 | Seurat + SingleR | scanpy + marker 面板 |
| 7 | 10 蛋白分子对接 | step7_dock.py | Fig7/Table1 | CB-Dock2 | 本地 AutoDock Vina（CB-Dock2 同引擎） |
| 8 | IHC 湿实验 | results/IHC_protocol.md | Fig5I | 湿实验 | 协议文档（不可计算复现） |

## 2. 环境与 R→Python 映射

`requirements.txt` 为准。关键映射（换 agent 时若坚持 R，按右列回译）：

- limma eBayes → step1 内自写 moderated-t（digamma/polygamma 估计先验）+ BH FDR
- sva::ComBat → `pycombat.pycombat.Combat(mode='p')`，**Y=samples×features**，X=保留协变量(tumor 指示)
- vegan::adonis → 自写 PERMANOVA（999 置换，Bray-Curtis）
- glmnet Lasso/Ridge/Enet → LogisticRegression(penalty=l1/l2/elasticnet)；λ↔C=1/λ（Lasso λ0.05→C20；Ridge λ1→C1；Enet λ0.1→C10, l1_ratio=alpha）
- mboost::glmBoost → GradientBoostingClassifier(loss='log_loss', max_depth=1, n=100, lr=0.1)
- GBM → GradientBoostingClassifier(max_depth=3, n=100, lr=0.1)；RF n=200；XGBoost lr=0.01 n=150；SVM C=1 γ=0.01 probability=True；LDA；GaussianNB；plsRglm → PLSRegression(3)+Logistic
- Stepglm[both/backward/forward] → AIC 逐步 logistic（**_aic 必须 solver='liblinear'**，lbfgs+C=1e6 会慢百倍）；单变量预筛 top30 加速（ documented 近似）
- survival/survminer → lifelines；surv_cutpoint → maxstat log-rank 扫描（0.25–0.75 分位）
- timeROC → Uno IPCW 自写（KM 删失权重 G(t)），bootstrap 200 CI
- CIBERSORT → NuSVR(nu=0.5, kernel='linear', C=1)，LM22 547 基因；混合矩阵转线性尺度 2^x−1；负权重 clip0 归一
- Seurat/SingleR → scanpy（leiden 0.6）+ 9 类 marker 均值注释
- CB-Dock2 → vina python（sf_name='vina', exhaustiveness=8, box 25Å）；受体 OpenBabel 准备（**必须 AddOption('r', OUTOPTIONS) 去 ROOT/BRANCH**）；配体 meeko

## 3. 数据获取与已验证死路（重要，换机器先读）

自动下载：`bash scripts/fetch_data.sh`（GEO 矩阵+平台表+TCGA+LM22+PubChem SDF）。大文件用 **8 连接分块并行**（NCBI 单连接限流 ~2MB/min，并行 ~20MB/min）；校验 `gzip -t` / `tar -tf` / Content-Length。

- GEO 矩阵：`https://ftp.ncbi.nlm.nih.gov/geo/series/GSEnnn/GSEXXXXX/matrix/GSEXXXXX_series_matrix.txt.gz`
- 平台注释：`.../geo/platforms/GPLnnn/GPLXXXX/annot/GPLXXXX.annot.gz` **404 死路** → 用 `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPLXXXX&targ=self&form=text&view=full` 全表
- TCGA：`tcga-xena-hub.s3...` AccessDenied、cbioportal-datahub 403、Firehose 000 **均死路** → `https://tcga.xenahubs.net/download/TCGA.ESCA.sampleMap/HiSeqV2.gz`、`.../ESCA_survival.txt`、`.../ESCA_clinicalMatrix`（302 跟随）
- LM22：`https://raw.githubusercontent.com/SiYangming/CIBERSORT-DATA/main/LM22.txt`
- PDB：files.rcsb.org 可能超时 → EBI 镜像 `https://www.ebi.ac.uk/pdbe/entry-files/download/pdbXXXX.ent`
- ChEMBL：API 间歇 500 需重试；BaP=CHEMBL31184；`/molecule/CHEMBL31184.json` + `/activity.json?molecule_chembl_id=...&limit=1000` 取 target_organism=Homo sapiens
- SwissTargetPrediction：纯 HTTP POST `predict.php` 需 `smiles`+`organism=Homo_sapiens`+`ioi=2`+Referer+cookie 链；结果 `result.php?job=<id>&organism=Homo_sapiens`（**不带 organism 报 Invalid request**）；浏览器 POST 可能隧道失败 → 用 curl
- PharmMapper：两步提交 `submitjob.html`(上传 SDF)→`submitdb.html`(d0..d25，同会话 cookie)；常 502 需重试；d8=1 人源靶点集
- CB-Dock2 `http://183.56.231.194:8001` 云主机不可达 → 本地 Vina（同引擎， documented 偏差）

## 4. 逐步参数（论文口径；默认值集中在 scripts/config.py，可被 config.json 覆盖）

- step1：探针折叠 keep highest-mean；线性尺度(median>30)才 log2；ComBat 保留 tumor 协变量；limma **FDR<0.05 且 |log2FC|>0.585**
- step2：三库并集∩DEGs；STRING combined_score≥0.4；enrichr GO_Biological_Process_2021 等 + KEGG_2021_Human（论文 KEGG 用 MSigDB c2.cp.kegg_legacy 超几何 P<0.05，enrichr 为等价替代）
- step3：116 组合枚举 = 22 单算法(10 基础+Enetα0.1–0.9×9+Stepglm×3) + 16 选择器×6 分类器 − 2 恒等(**只排除 RF+RF、glmBoost+glmBoost；GBM+GBM 保留**)；5 折 CV；AUC 阈 0.7；最佳组合取 train AUC 最大
- step4：risk=transported logistic 线性预测子（TCGA 内 z-score）；cutpoint maxstat；Cox 报 per-SD 与 high/low 两版；timeROC 1/3 年；**另出 Lasso-Cox(TCGA 拟合, penalizer=0.01, l1_ratio=1) 风险变体**（论文风险构造未完全明确时的最佳近似）
- step5：RF500 TreeExplainer；force 画最低/最高风险样本
- step6：QC 200<n_genes<6000、mt<20%；HVG2000；PCA30；neighbors15/20pcs；leiden0.6；9 类 marker 面板见脚本 MARK；score_genes(12 基因)
- step7：box 中心=最大非辅因子 HET 配体残基中心（辅因子黑名单 FAD/NAD/HEM…），25Å；exhaustiveness 8

## 5. 靶点池口径决策（复现核心，必读）

活体三库版本漂移：本包实测并集 258/交集 15，论文 479/82 → 纯 live 池**复不出**论文 12 核心基因。
step3 用 `POOL_MODE` 环境变量（或自动默认）选池：
- **reference**：`results/paper_candidates_transcribed.txt` = 论文 Fig2F PPI 节点转录 70 基因（含全部 12 核心）。下游与论文一致；live 三库结果作平行对照。**仅用于"复现某篇特定论文、要对上它的数字"**。
- **live**：`results/candidates_82.csv` = step2 实时三库并集∩DEGs。**自己的新课题/新方向（没有要对标的论文）一律选这个**——此时不存在"论文参考池"，reference/mixed 无意义；核心基因由你自己的 ML 从 live 池选出，报你自己的数字，无"偏差"概念。
- **mixed**：两者并集。口径不清、审稿难解释，**不推荐**。
自动默认：有 transcribed 文件→reference；没有→live。故全新项目解压后直接跑即为 live，无需手改。
换方向复现另一篇论文时：先跑 live 三库；若与目标论文池偏差大，转录目标论文 PPI/Venn 图标签作 reference 池（高分辨率原图从出版商站点抓，别用缩略图）。

## 6. 换方向清单（暴露物×癌种）——配置驱动，零脚本手改

把 `config_template.json` 复制为包根 `config.json` 并改值即可；所有脚本经 `scripts/config.py` 读取，未填的键回退 BaP×ESCC 默认。对应键：
1. 暴露物：`exposure.{name,pubchem_cid,chembl_id,smiles,sdf}`（fetch_data.sh 仍按 CID/ChEMBL 抓靶点与 SDF）。
2. 癌种发现集：`disease.discovery_geo`（GSE→GPL）；分组优先用已验证启发式，新数据集走通用 characteristics 解析，错标用 `group_override`（GSM→tumor/normal）覆盖；发现集缺两类会直接报错。
3. 外部验证：`disease.external_geo`（有 normal+tumor）；纯肿瘤集放 `descriptive_geo`。
4. TCGA：`disease.{tcga_cohort,tcga_expr,tcga_surv,tcga_clin}`（同 URL 模式换 cohort）。
5. 单细胞：`disease.{singlecell_geo,singlecell_tar}`；`markers` 面板按癌种换组织特异 marker；`singlecell.{doublet,integrate,leiden_res,exclude}` 控制 scrublet/harmony/分辨率/坏样本。
6. 对接：`docking_targets`（[基因,PDB,可选论文亲和力]）；自动输出残基接触表 contact_residues。
7. anchor：`anchor_core_genes`（step4/5 的 paper12 模式）；自己新课题可设为自己的核心或留空跑 repro。
8. 靶点池：`candidate_pool_mode`（auto/live/reference/mixed），新课题用 live。
9. IHC：IHC_protocol.md 抗体换核心基因对应货号（`ihc_antibodies` 仅文档）。

## 7. 验收对照（BaP×ESCC 论文参考值）

479 靶点(324/42/88 独有)；1729 DEGs；82 交集；12 核心 ACOT9 ACOX3 AURKA HMGCR INHBA MMP3 MSR1 SHC1 SORT1 MAOB MMP13 CDK4；单基因 AUC>0.85；综合 0.985(0.966–1.000)；TCGA HR 5.396(2.097–13.889) P=0.000474；1年 0.747 3年 0.857；SHAP 序 AURKA>MMP13>INHBA>SHC1>SORT1>CDK4>MAOB>ACOX3>MMP3>HMGCR>MSR1>ACOT9；单细胞 13560/9 类，score 最高 tissue stem→CMP/monocyte；对接 MAOB−13.8 AURKA−11.2 INHBA−10.4 MMP3−10.1 CDK4−9.4 MMP13−8.8 SORT1−8.7 SHC1−7.5 HMGCR−7.4 MSR1−6.9。
允许偏差：数据库版本、ML 随机种子、Vina box → 数值±10–20% 且**排序/方向一致**即视为复现成功。

## 8. 常见坑 FAQ

- pycombat 输入方向 samples×features；merged_samples.json 键是 `group` 不是 `groups`
- gene_level 返回 genes×samples，外部验证记得 `.T`
- _aic 用 liblinear；saga Enet max_iter≤3000 tol1e-3
- OBabel 受体 PDBQT 必须 rigid('r')，否则 Vina 报 ROOT 错
- 116 枚举恒等对只排 2 个；pkill -f 会杀自身 wrapper（用 pgrep -x + /proc/cmdline 过滤）
- NCBI 大文件单连接限流 → 分块并行；**块内超时重试必须用 range 偏移手动续传**（整块重下永远下不完）；gzip -t 校验后再用
- **ftp.ncbi.nlm.nih.gov 的 HTTPS 对 Range 请求返 404**（会话中途会变）→ 换 `https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSEXXXXX&format=file&file=<文件名>`（-L 后 206 支持 range）
- CIBERSORT NuSVR **必须缩放 X 与 y**（e1071::svm 默认 scale=TRUE，sklearn 不缩放 → libsvm QP 病态，单拟合 40s vs 0.2s）；权重反缩放 w*sd_y/sd_X
- 截断 tar 提取：tarfile.getmember 会全量扫描触发 ReadError → 手动走 512 字节头、按完整成员字节范围提取（step6 SC_PARTIAL=1）
- GEO 单细胞命名 GSMxxxx_1T_{matrix.mtx,barcodes.tsv,features.tsv}.gz → 需专门分支（mmread+转置）
- 新版 anndata 无 `.concatenate` → `anndata.concat(list, batch_key=..., join='inner', index_unique='-')`
- GEO 源沉积可能自带坏样本（如 GSE196756 的 3N mtx 有效行仅 2.3M/16.8M，mmread C++ abort 不可捕获）→ 用 SC_EXCLUDE 前缀跳过，不要 try/except
- 长截图>6000px 会被视觉过滤 → Pillow 切片(带重叠)逐片读
- 论文图缩略图读不清标签 → 出版商原图（Frontiers: /files/Articles/<id>/xml-images/fimmu-17-<article>-g00N.webp）

## 9. 交付物清单

results/：geo_summary.json、batch_qc_metrics.json、deg_significant.csv、bap_targets_by_db.json、candidates_*.csv、ppi_hubs.json、enrichment_go_kegg.csv、ml116_auc.csv、best_model.json、single_gene_auc.csv、combined_roc_ci.json、tcga_cox_*.csv、tcga_timeroc_*.json、cibersort_fractions.csv、shap_bar_*.csv、sc_cluster_score_*.csv、docking_scores.csv、IHC_protocol.md、report.md
results/figs/：fig2AB_pca、fig2C_volcano、fig2D_heatmap、fig1B_venn_targets、fig2E_venn_intersect、fig2F_ppi、fig2G_go_*、fig2H_kegg、fig3A_ml116_heatmap、fig3B_roc_train_ext、fig3C_nomogram、fig3D_calibration、fig3E_dca、fig4A_km_*、fig4B_timeroc_*、fig4C_immune_heatmap_*、fig4D_immune_box_*、fig5A–D_*、fig6A–D_*、fig7_docking

## 10. v3 优化（配置驱动 / 审计 / 自检 / R 后端 / 单细胞与对接增强）

- **配置驱动**：`scripts/config.py` 集中默认值；包根 `config.json` 覆盖（见 §6）。换方向不再手改脚本。
- **稳健分组**：parse_geo 已验证启发式优先 + 通用 characteristics 回退 + `group_override` + 发现集两类断言（错标立即报错）。
- **审计**：`scripts/provenance.py` 写 `results/provenance.json`（Python/包版本、种子、日期、输入 sha256、config 哈希）；`requirements.txt` 已钉版。
- **幂等 run_all**：`scripts/run_all.sh` 先跑 `selftest.py`（合成小数据查 anndata/pycombat/NuSVR/vina/shap/12 算法 API 漂移），各步有 marker 存在即跳过，`FORCE=1` 全重跑；结束写 provenance。
- **单细胞增强（默认关，保持复现数值）**：`singlecell.doublet=true` 启 scrublet 去双胞；`integrate=true` 启 harmony 跨样本整合；`leiden_res` 可调分辨率。需 `pip install scrublet harmonypy`。
- **对接增强**：`docking_scores.csv` 新增 `contact_residues`（4.5Å 内受体残基，对应论文 Table1 口径）；box 仍为最大非辅因子 HET 配体中心。
- **R 后端镜像（可选）**：`scripts_r/01_limma_sva_vegan.R`、`02_survival_timeroc_cibersort.R`、`03_glmnet_seurat_singler.R`，与 Python 结果互校、消除近似偏差；需 R + limma/sva/vegan/survival/survminer/timeROC/e1071/Seurat/SingleR/celldex/glmnet/randomForest/gbm。
- 仍保留的已知缺口：PharmMapper 结果端点不可用（live 池=ChEMBL+Swiss）；单细胞 8/9 类（tissue stem 并入上皮，可用 doublet/integrate/参考注释改善）；TCGA HR 量级与论文差异见 report.md。