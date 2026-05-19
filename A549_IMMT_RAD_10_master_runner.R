# ============================================================
# A549 Radiation + IMMT KO — 主运行器
# ============================================================
# 实验: A549 + 6 Gy γ-ray 3时间点 + IMMT 虚拟敲除
# 使用: Rscript A549_IMMT_RAD_10_master_runner.R
# ============================================================

Sys.setlocale("LC_ALL", "en_US.UTF-8")
options(warn = 1)
setwd(dirname(sys.frame(1)$ofile))
setwd("d:/Desktop/bayes/lung/my-r-project/A549_Radiation_IMMT_KO")

source("A549_IMMT_RAD_00_shared_functions.R")

cat("\n")
cat("╔══════════════════════════════════════════════════╗\n")
cat("║  A549 Radiation + IMMT Virtual Knockout         ║\n")
cat("║  Data: GSE211617, 3 timepoints (0h/2h/6h)      ║\n")
cat("║  Target: IMMT (Mitofilin/MIC60)                 ║\n")
cat("╚══════════════════════════════════════════════════╝\n")
cat("Date:", as.character(Sys.time()), "\n\n")

# Package check
required_pkgs <- c("Seurat","Matrix","ggplot2","ggrepel","scTenifoldKnk",
                   "pheatmap","gridExtra","clusterProfiler","org.Hs.eg.db")
missing <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) {
  cat("[WARNING] Missing:", paste(missing, collapse=", "), "\n")
  cat("Install:\n  devtools::install_github('cailab-tamu/scTenifoldKnk')\n  BiocManager::install(c('clusterProfiler','org.Hs.eg.db'))\n\n")
} else cat("[OK] All packages.\n\n")

# Step definitions
steps <- list(
  list(num=1, desc="Cell QC",             scr="A549_IMMT_RAD_01_cell_qc.R",
       chk=function() file.exists(file.path(RESULT_DIR,"IMMT_RAD_01_qc_report.txt"))),
  list(num=2, desc="HVG Selection",        scr="A549_IMMT_RAD_02_hvg_selection.R",
       chk=function() file.exists(file.path(RESULT_DIR,"IMMT_RAD_02_hvg_genes.txt"))),
  list(num=3, desc="Knockout Execution",   scr="A549_IMMT_RAD_03_run_knockout.R",
       chk=function() file.exists(file.path(RESULT_DIR,"IMMT_RAD_03_ko_result_IR_6h.rds"))),
  list(num=4, desc="Significance",         scr="A549_IMMT_RAD_04_significance.R",
       chk=function() file.exists(file.path(RESULT_DIR,"IMMT_RAD_04_significant_genes.csv"))),
  list(num=5, desc="Gene Set Analysis",    scr="A549_IMMT_RAD_05_gene_set_analysis.R",
       chk=function() file.exists(file.path(RESULT_DIR,"IMMT_RAD_05_set_summary.csv"))),
  list(num=6, desc="Pathway Enrichment",   scr="A549_IMMT_RAD_06_enrichment.R",
       chk=function() file.exists(file.path(RESULT_DIR,"IMMT_RAD_06_enrichment_summary.txt"))),
  list(num=7, desc="Time Series",          scr="A549_IMMT_RAD_07_time_series.R",
       chk=function() file.exists(file.path(RESULT_DIR,"IMMT_RAD_07_time_dynamic.csv"))),
  list(num=8, desc="Cross-Comparison",     scr="A549_IMMT_RAD_08_cross_comparison.R",
       chk=function() TRUE),
  list(num=9, desc="Final Outputs",        scr="A549_IMMT_RAD_09_final_outputs.R",
       chk=function() file.exists(file.path(RESULT_DIR,"IMMT_RAD_F6_combined_overview.png")))
)

t_total <- Sys.time()
status <- character(length(steps))

for (i in seq_along(steps)) {
  s <- steps[[i]]
  cat(sprintf("\n═══ Step %02d: %s ═══\n", s$num, s$desc))
  if (s$chk()) {
    cat(sprintf("[SKIP] Output exists.\n"))
    status[i] <- "SKIPPED"; next
  }
  t0 <- Sys.time()
  status[i] <- tryCatch({ source(s$scr); "OK" }, error = function(e) { cat("ERROR:", e$message, "\n"); "FAILED" })
  cat(sprintf("[%s] %.0f min\n", status[i], difftime(Sys.time(), t0, units = "mins")))
  if (status[i] == "FAILED") break
  gc()
}

cat("\n══════ Pipeline Complete ══════\n")
cat(sprintf("Total: %.0f min\n", difftime(Sys.time(), t_total, units = "mins")))
for (i in seq_along(steps)) cat(sprintf("  %02d %-22s [%s]\n", steps[[i]]$num, steps[[i]]$desc, status[i]))
