# A549 IMMT KO — 步骤04: 显著性分析
source("A549_IMMT_RAD_00_shared_functions.R")

cat("\n[04] Loading KO results...\n")
ko_results <- list(); dr_list <- list()
for (cond in CONDITIONS) {
  fpath <- file.path(RESULT_DIR, sprintf("IMMT_RAD_03_ko_result_%s.rds", cond))
  ko_results[[cond]] <- readRDS(fpath)
  dr_list[[cond]] <- ko_results[[cond]]$diffRegulation
  cat(sprintf("  %s: %d genes\n", cond, nrow(dr_list[[cond]])))
}

sig_list <- list()
for (tier in names(SIG_THRESHOLDS)) {
  sig_list[[tier]] <- list()
  for (cond in CONDITIONS) {
    sig_list[[tier]][[cond]] <- extract_significant(dr_list[[cond]],
      p_threshold = SIG_THRESHOLDS[[tier]]$p, z_threshold = SIG_THRESHOLDS[[tier]]$z)
  }
}

cat("\n[04] Significance Summary:\n")
for (tier in names(SIG_THRESHOLDS)) {
  cat(sprintf("  %s: ", tier))
  for (cond in CONDITIONS) cat(sprintf("%s=%d ", cond, nrow(sig_list[[tier]][[cond]])))
  cat("\n")
}

# overlap
cat("\n[04] Gene overlap (standard):\n")
s_std <- sig_list[["standard"]]
for (pair in list(c("Control","IR_2h"), c("Control","IR_6h"), c("IR_2h","IR_6h"))) {
  ov <- compute_overlap(s_std[[pair[1]]], s_std[[pair[2]]])
  cat(sprintf("  %s vs %s: shared=%d | %s-only=%d | %s-only=%d\n",
    pair[1], pair[2], length(ov$shared), pair[1], length(ov$a_only), pair[2], length(ov$b_only)))
}
three_shared <- Reduce(intersect, lapply(s_std, `[[`, "gene"))
cat(sprintf("  All 3 shared: %d\n", length(three_shared)))

# Build merged table
all_genes <- unique(unlist(lapply(dr_list, `[[`, "gene")))
sig_table <- data.frame(
  gene = all_genes,
  Z_Control = dr_list[["Control"]]$Z[match(all_genes, dr_list[["Control"]]$gene)],
  Z_IR_2h   = dr_list[["IR_2h"]]$Z[match(all_genes, dr_list[["IR_2h"]]$gene)],
  Z_IR_6h   = dr_list[["IR_6h"]]$Z[match(all_genes, dr_list[["IR_6h"]]$gene)],
  p_Control = dr_list[["Control"]]$p.adj[match(all_genes, dr_list[["Control"]]$gene)],
  p_IR_2h   = dr_list[["IR_2h"]]$p.adj[match(all_genes, dr_list[["IR_2h"]]$gene)],
  p_IR_6h   = dr_list[["IR_6h"]]$p.adj[match(all_genes, dr_list[["IR_6h"]]$gene)],
  stringsAsFactors = FALSE
)
for (tier in names(SIG_THRESHOLDS))
  for (cond in CONDITIONS)
    sig_table[[sprintf("sig_%s_%s", tier, cond)]] <- sig_table$gene %in% sig_list[[tier]][[cond]]$gene

write.csv(sig_table, file.path(RESULT_DIR, "IMMT_RAD_04_significant_genes.csv"), row.names = FALSE)

sink(file.path(RESULT_DIR, "IMMT_RAD_04_summary.txt"))
cat("===== IMMT KO Significance =====\nDate:", as.character(Sys.time()), "\n\n")
for (cond in CONDITIONS) {
  cat(sprintf("--- %s Top10 ---\n", cond))
  top <- head(s_std[[cond]][order(-abs(s_std[[cond]]$Z)), ], 10)
  for (i in seq_len(nrow(top))) cat(sprintf("  %-12s Z=%+.3f p=%.2e\n", top$gene[i], top$Z[i], top$p.adj[i]))
  cat("\n")
}
cat("--- IMMT self-effect ---\n")
for (cond in CONDITIONS) {
  r <- dr_list[[cond]][dr_list[[cond]]$gene == PARAMS$target, ]
  cat(sprintf("  %s: Z=%.2f FC=%.0f p=%.2e\n", cond, r$Z, r$FC, r$p.adj))
}
sink()
cat("===== 步骤04 完成 =====\n")
