# R backend mirror of step1 (limma / sva ComBat / vegan adonis+silhouette).
# Optional alternative to the Python port; run where R + these libs are installed.
# Inputs: data_reference/merged_corrected.pkl is Python-only; instead start from per-GSE matrices.
suppressPackageStartupMessages({library(limma); library(sva); library(vegan)})
args <- commandArgs(TRUE); base <- if (length(args)) args[1] else "."
res <- file.path(base, "results"); dir.create(res, showWarnings = FALSE)

# --- merge gene-level matrices (provide your own gene x sample list `mats` and batch vector) ---
# mats <- list(GSE157804 = ..., GSE161533 = ..., GSE20347 = ...)  # genes x samples, log2
# common <- Reduce(intersect, lapply(mats, rownames)); X <- do.call(cbind, lapply(mats, function(m) m[common, ]))
# batch <- rep(names(mats), sapply(mats, ncol)); group <- ...  # tumor/normal per sample
# Xc <- ComBat(dat = X, batch = batch, mod = model.matrix(~ group))
# write.csv(Xc, file.path(res, "merged_corrected_R.csv"))

# --- limma DE ---
# design <- model.matrix(~ 0 + factor(group)); colnames(design) <- levels(factor(group))
# fit <- lmFit(Xc, design); fit <- eBayes(contrasts.fit(fit, makeContrasts(tumor - normal, levels = design)))
# tt <- topTable(fit, number = Inf, sort.by = "none")
# write.csv(tt, file.path(res, "deg_limma_R.csv"))

# --- vegan adonis / silhouette on batch-corrected PCA ---
# pc <- prcomp(t(Xc), scale. = FALSE)$x[, 1:10]
# print(adonis2(pc ~ batch + group, permutations = 999))
# print(mean(silhouette(as.integer(factor(group)), dist(pc))[, 3]))
cat("R step1 mirror loaded; uncomment with your matrices to run.\n")