# R backend mirror of step4 (survival Cox/KM, timeROC Uno IPCW, CIBERSORT nu-SVR).
suppressPackageStartupMessages({library(survival); library(survminer); library(timeROC); library(e1071)})
args <- commandArgs(TRUE); base <- if (length(args)) args[1] else "."
res <- file.path(base, "results"); dat <- file.path(base, "data_reference")

# --- TCGA expr + survival ---
expr <- read.delim(file.path(dat, "TCGA_ESCA_HiSeqV2.gz"), row.names = 1, check.names = FALSE)
expr <- t(expr)
sv <- read.delim(file.path(dat, "ESCA_survival.txt")); sv <- sv[!is.na(sv$OS) & sv$OS.time > 0, ]
rownames(sv) <- sv$sample; sv <- sv[intersect(rownames(sv), rownames(expr)), ]
core <- strsplit(readLines(file.path(res, "paper12_genes.txt")), ",")[[1]]  # or your core genes
core <- core[core %in% colnames(expr)]
X <- scale(expr[rownames(sv), core]); w <- colMeans(X)  # replace with Cox weights if desired
rs <- as.numeric(X %*% w); sv$rs <- rs
sv$grp <- ifelse(rs > median(rs), "high", "low")
fit <- coxph(Surv(OS.time, OS) ~ rs, data = sv); print(summary(fit))
km <- survfit(Surv(OS.time, OS) ~ grp, data = sv); print(surv_pvalue(km))
# ggsave(file.path(res, "figs", "km_R.pdf"), ggsurvplot(km, pval = TRUE)$plot)

# --- timeROC (Uno IPCW) at 1/3/5 y ---
tr <- timeROC(T = sv$OS.time, delta = sv$OS, marker = sv$rs, cause = 1,
              times = c(365, 1095, 1825), iid = TRUE)
print(tr$AUC)

# --- CIBERSORT (LM22, nu-SVR linear, quantile-normalise mixture) ---
lm22 <- read.delim(file.path(dat, "LM22.txt"), row.names = 1, check.names = FALSE)
mix <- expr[rownames(sv), intersect(rownames(lm22), colnames(expr))]
mix <- t(apply(mix, 1, function(x) { r <- rank(x); qnorm((r - 0.5) / length(r)) }))  # per-sample QN
sig <- lm22[rownames(mix), ]
fr <- t(apply(mix, 1, function(y) {
  m <- svm(x = sig, y = y, type = "nu-regression", kernel = "linear", nu = 0.25, cost = 1, scale = TRUE)
  w <- m$coefs %*% m$SV; w[w < 0] <- 0; w / sum(w)
}))
colnames(fr) <- colnames(sig); write.csv(fr, file.path(res, "cibersort_fractions_R.csv"))
cat("R step4 mirror done.\n")