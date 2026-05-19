# A549 IMMT KO — 步骤03: scTenifoldKnk ×3 (Control/IR_2h/IR_6h)
source("A549_IMMT_RAD_00_shared_functions.R")
suppressPackageStartupMessages({library(scTenifoldKnk); library(Matrix)})

cat("\n[03] Loading HVG matrices...\n")
hvg_mats <- list()
for (cond in CONDITIONS) {
  fpath <- file.path(DATA_DIR, sprintf("IMMT_%s_hvg_matrix.rds", cond))
  if (!file.exists(fpath)) stop("Missing: ", fpath)
  hvg_mats[[cond]] <- readRDS(fpath)
  cat(sprintf("  %s: %d x %d\n", cond, nrow(hvg_mats[[cond]]), ncol(hvg_mats[[cond]])))
}

for (cond in CONDITIONS) {
  if (!PARAMS$target %in% rownames(hvg_mats[[cond]]))
    stop(sprintf("IMMT not in %s!", cond))
}
cat(sprintf("[OK] IMMT in all matrices\n"))

set.seed(PARAMS$seed)
ko_results <- list()
for (cond in CONDITIONS) {
  cat(sprintf("\n── %s ──\n", cond))
  t0 <- Sys.time()
  ko_results[[cond]] <- tryCatch({
    scTenifoldKnk(countMatrix = hvg_mats[[cond]], gKO = PARAMS$target,
      qc = FALSE, nc_nNet = PARAMS$nc_nNet, nc_nCells = PARAMS$nc_nCells,
      nc_nComp = PARAMS$nc_nComp, td_K = PARAMS$td_K, nCores = PARAMS$nCores)
  }, error = function(e) { cat("ERROR:", e$message, "\n"); NULL })
  if (!is.null(ko_results[[cond]])) {
    fname <- file.path(RESULT_DIR, sprintf("IMMT_RAD_03_ko_result_%s.rds", cond))
    saveRDS(ko_results[[cond]], fname)
    dr <- ko_results[[cond]]$diffRegulation
    cat(sprintf("  OK (%.0f min) | %d genes | IMMT Z=%.2f\n",
      difftime(Sys.time(), t0, units="mins"), nrow(dr), dr$Z[dr$gene==PARAMS$target]))
  }
  gc()
}

cat("\n===== 步骤03 完成 =====\n")
