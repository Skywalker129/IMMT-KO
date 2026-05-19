# A549 IMMT KO — 步骤02: HVG筛选
source("A549_IMMT_RAD_00_shared_functions.R")
suppressPackageStartupMessages({library(Seurat); library(Matrix)})

cat("\n[02] Loading QC matrices...\n")
qc_mats <- list()
for (cond in CONDITIONS) {
  fpath <- file.path(DATA_DIR, sprintf("IMMT_%s_qc_matrix.rds", cond))
  if (!file.exists(fpath)) stop("Missing: ", fpath)
  qc_mats[[cond]] <- readRDS(fpath)
  cat(sprintf("  %s: %d x %d\n", cond, nrow(qc_mats[[cond]]), ncol(qc_mats[[cond]])))
}

cat("\n[02] HVG per condition (n=", PARAMS$n_hvg, ")...\n")
hvg_sets <- list()
for (cond in CONDITIONS) {
  hvg_sets[[cond]] <- find_hvgs_seurat(qc_mats[[cond]], PARAMS$n_hvg)
  cat(sprintf("  %s: %d\n", cond, length(hvg_sets[[cond]])))
}

hvg_union <- unique(unlist(hvg_sets))
hvg_union <- union(hvg_union, PARAMS$target)

# 强制保留核心线粒体基因
essential_mito <- c("IMMT","CHCHD3","CHCHD6","MICOS10","MICOS13","DNAJC11",
  "MT-CO1","MT-CO2","MT-CO3","MT-ND1","MT-ND2","MT-ND4","MT-ND5",
  "MT-ATP6","MT-ATP8","MT-CYB","MFN1","MFN2","OPA1","DNM1L","FIS1",
  "POLG","POLG2","TFAM","TWNK","BAX","BCL2","CASP3","CYCS","VDAC1","VDAC2",
  "DIAPH1","DIAPH2","DIAPH3")
hvg_union <- union(hvg_union, essential_mito)
present_in_any <- unique(unlist(lapply(qc_mats, rownames)))
hvg_final <- intersect(hvg_union, present_in_any)
cat(sprintf("  HVG final: %d genes\n", length(hvg_final)))

cat("\n[02] Building HVG matrices...\n")
hvg_mats <- list()
for (cond in CONDITIONS) {
  common <- intersect(hvg_final, rownames(qc_mats[[cond]]))
  hvg_mats[[cond]] <- qc_mats[[cond]][common, , drop = FALSE]
  saveRDS(hvg_mats[[cond]], file.path(DATA_DIR, sprintf("IMMT_%s_hvg_matrix.rds", cond)))
  cat(sprintf("  %s: %d x %d\n", cond, nrow(hvg_mats[[cond]]), ncol(hvg_mats[[cond]])))
}
writeLines(hvg_final, file.path(RESULT_DIR, "IMMT_RAD_02_hvg_genes.txt"))

cat("\n[02] HVG overlap:\n")
cat(sprintf("  Ctl∩IR2h: %d | Ctl∩IR6h: %d | IR2h∩IR6h: %d | All3: %d\n",
  length(intersect(hvg_sets[["Control"]], hvg_sets[["IR_2h"]])),
  length(intersect(hvg_sets[["Control"]], hvg_sets[["IR_6h"]])),
  length(intersect(hvg_sets[["IR_2h"]], hvg_sets[["IR_6h"]])),
  length(Reduce(intersect, hvg_sets))))
cat("===== 步骤02 完成 =====\n")
