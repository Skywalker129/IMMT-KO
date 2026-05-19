# A549 IMMT KO — 步骤01: 细胞QC
source("A549_IMMT_RAD_00_shared_functions.R")
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(ggplot2); library(gridExtra)})

MAX_MT_PCT <- 20; MIN_NFEATURE <- 200; MAX_NFEATURE <- 6000; MIN_NCOUNT <- 500

cat("\n[01] Loading 10x matrices...\n")
raw_mats <- list()
for (cond in CONDITIONS) {
  d <- SAMPLE_DIRS[[cond]]
  if (!dir.exists(d)) stop("Dir not found: ", d)
  raw_mats[[cond]] <- Read10X(d)
  cat(sprintf("  %s: %d genes x %d cells\n", cond, nrow(raw_mats[[cond]]), ncol(raw_mats[[cond]])))
}

qc_filter <- function(count_mat, label) {
  seu <- CreateSeuratObject(counts = count_mat, project = label)
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  n_before <- ncol(seu)
  metrics <- data.frame(nFeature = seu$nFeature_RNA, nCount = seu$nCount_RNA, pctMT = seu$percent.mt)
  seu <- subset(seu, nFeature_RNA > MIN_NFEATURE & nFeature_RNA < MAX_NFEATURE & nCount_RNA > MIN_NCOUNT & percent.mt < MAX_MT_PCT)
  n_after <- ncol(seu)
  cat(sprintf("[%s] QC: %d -> %d cells (%.1f%%)\n", label, n_before, n_after, 100*n_after/n_before))
  list(matrix = GetAssayData(seu, layer = "counts"), n_before = n_before, n_after = n_after, metrics = metrics)
}

qc_results <- list()
for (cond in CONDITIONS) {
  qc_results[[cond]] <- qc_filter(raw_mats[[cond]], cond)
  saveRDS(qc_results[[cond]]$matrix, file.path(DATA_DIR, sprintf("IMMT_%s_qc_matrix.rds", cond)))
}

sink(file.path(RESULT_DIR, "IMMT_RAD_01_qc_report.txt"))
cat("===== IMMT KO QC Report =====\nDate:", as.character(Sys.time()), "\n\n")
cat(sprintf("Filters: MT%%<%d, %d<nFeature<%d, nCount>%d\n\n", MAX_MT_PCT, MIN_NFEATURE, MAX_NFEATURE, MIN_NCOUNT))
for (cond in CONDITIONS) {
  q <- qc_results[[cond]]
  cat(sprintf("%s: %d -> %d cells (%.1f%%)\n", cond, q$n_before, q$n_after, 100*q$n_after/q$n_before))
}
sink()

df_before <- do.call(rbind, lapply(CONDITIONS, function(cond) cbind(qc_results[[cond]]$metrics, Condition = cond)))
plot_m <- function(df, met, ylab, logS = FALSE) {
  p <- ggplot(df, aes(x = Condition, y = .data[[met]], fill = Condition)) +
    geom_violin(alpha = 0.7, draw_quantiles = 0.5, linewidth = 0.3) +
    scale_fill_manual(values = PALETTE[CONDITIONS]) + labs(y = ylab, x = "") +
    theme_minimal(12) + theme(legend.position = "none")
  if (logS) p <- p + scale_y_log10()
  p
}
p1 <- plot_m(df_before, "nFeature", "Genes/cell (log10)", TRUE) + ggtitle(sprintf("Pre-QC: nFeature (%d-%d)", MIN_NFEATURE, MAX_NFEATURE))
p2 <- plot_m(df_before, "nCount", "UMI/cell (log10)", TRUE) + ggtitle(sprintf("Pre-QC: nCount (min=%d)", MIN_NCOUNT))
p3 <- plot_m(df_before, "pctMT", "MT%") + geom_hline(yintercept = MAX_MT_PCT, linetype = "dashed", color = "#D64045") + ggtitle(sprintf("Pre-QC: MT%% (th=%d%%)", MAX_MT_PCT))
png(file.path(RESULT_DIR, "IMMT_RAD_01_qc_violins.png"), width = 14, height = 5, units = "in", res = 150)
grid.arrange(p1, p2, p3, nrow = 1)
dev.off()
cat("\n===== 步骤01 完成 =====\n")
