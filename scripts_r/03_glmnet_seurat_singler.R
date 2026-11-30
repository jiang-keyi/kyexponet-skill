# R backend mirror of step3 (glmnet/RF/GBM combo sweep) + step6 (Seurat + SingleR reference annotation).
suppressPackageStartupMessages({library(glmnet); library(randomForest); library(gbm); library(Seurat); library(SingleR); library(celldex)})
args <- commandArgs(TRUE); base <- if (length(args)) args[1] else "."
res <- file.path(base, "results")

# --- combo sweep example (extend to the 116 grid as in Python step3) ---
# X <- as.matrix(read.csv(file.path(res, "candidates_matrix.csv"), row.names = 1)); y <- ...
# for (lam in c(0.01, 0.05, 0.1)) { cv <- cv.glmnet(X, y, family = "binomial", alpha = 1, lambda = lam)
#   keep <- which(coef(cv, s = lam)[-1] != 0); ... }
# rf <- randomForest(factor(y) ~ ., data = data.frame(X, y = y)); ...

# --- Seurat + SingleR on the single-cell counts ---
# counts <- Read10X(data.dir = "data/sc/<sample>/"); obj <- CreateSeuratObject(counts)
# obj <- NormalizeData(obj); obj <- FindVariableFeatures(obj); obj <- ScaleData(obj)
# obj <- RunPCA(obj); obj <- FindNeighbors(obj, dims = 1:20); obj <- FindClusters(obj, resolution = 0.6)
# obj <- RunUMAP(obj, dims = 1:20)
# ref <- celldex::HumanPrimaryCellAtlasData()
# pred <- SingleR(test = GetAssayData(obj, slot = "data"), ref = ref, labels = ref$label.main)
# obj$celltype <- pred$labels
# saveRDS(obj, file.path(res, "seurat_annotated_R.rds"))
cat("R step3/step6 mirror loaded; uncomment with your matrices to run.\n")