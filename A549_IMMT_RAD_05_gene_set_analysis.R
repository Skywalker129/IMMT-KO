# A549 IMMT KO — 步骤05: 线粒体基因集分析
source("A549_IMMT_RAD_00_shared_functions.R")

cat("\n[05] Loading significance data...\n")
sig_df <- read.csv(file.path(RESULT_DIR, "IMMT_RAD_04_significant_genes.csv"), stringsAsFactors = FALSE)
all_genes <- sig_df$gene

sig_genes <- list()
for (cond in CONDITIONS) {
  col <- sprintf("sig_standard_%s", cond)
  sig_genes[[cond]] <- sig_df$gene[sig_df[[col]]]
  cat(sprintf("  %s: %d sig\n", cond, length(sig_genes[[cond]])))
}

process_set <- function(set_name, set_genes) {
  present <- intersect(set_genes, all_genes)
  if (length(present) == 0) return(NULL)
  idx <- match(present, sig_df$gene); sub <- sig_df[idx, ]
  N <- length(all_genes); K <- length(present)
  hyper_p <- sapply(CONDITIONS, function(cond) {
    k <- sum(sub[[sprintf("sig_standard_%s", cond)]], na.rm = TRUE)
    phyper(k - 1, K, N - K, length(sig_genes[[cond]]), lower.tail = FALSE)
  })
  gene_scores <- data.frame(set = set_name, gene = sub$gene,
    Z_Control = sub$Z_Control, Z_IR_2h = sub$Z_IR_2h, Z_IR_6h = sub$Z_IR_6h,
    sig_Ctl = sub$sig_standard_Control, sig_I2 = sub$sig_standard_IR_2h, sig_I6 = sub$sig_standard_IR_6h)
  summary <- data.frame(set = set_name, n_total = length(set_genes),
    n_detected = length(present), n_sig_Ctl = sum(sub$sig_standard_Control),
    n_sig_IR2 = sum(sub$sig_standard_IR_2h), n_sig_IR6 = sum(sub$sig_standard_IR_6h),
    meanZ_Ctl = mean(abs(sub$Z_Control), na.rm = TRUE),
    meanZ_IR2 = mean(abs(sub$Z_IR_2h), na.rm = TRUE),
    meanZ_IR6 = mean(abs(sub$Z_IR_6h), na.rm = TRUE),
    p_Ctl = hyper_p["Control"], p_IR2 = hyper_p["IR_2h"], p_IR6 = hyper_p["IR_6h"])
  list(scores = gene_scores, summary = summary)
}

cat("\n[05] Processing gene sets...\n")
gs_results <- lapply(names(MITO_GENE_SETS), function(nm) process_set(nm, MITO_GENE_SETS[[nm]]))
names(gs_results) <- names(MITO_GENE_SETS)
gs_results <- gs_results[!sapply(gs_results, is.null)]

all_scores <- do.call(rbind, lapply(gs_results, `[[`, "scores"))
all_summary <- do.call(rbind, lapply(gs_results, `[[`, "summary"))

write.csv(all_scores, file.path(RESULT_DIR, "IMMT_RAD_05_gene_scores.csv"), row.names = FALSE)
write.csv(all_summary, file.path(RESULT_DIR, "IMMT_RAD_05_set_summary.csv"), row.names = FALSE)

cat("\n[05] Gene Set Enrichment:\n")
cat(sprintf("%-22s %4s %4s %4s %4s %4s %6s %6s %6s %6s %6s %6s\n",
  "Set","Tot","Det","SCtl","SI2","SI6","|Z|C","|Z|2","|Z|6","pCtl","pI2","pI6"))
cat(strrep("-", 105), "\n")
for (i in seq_len(nrow(all_summary))) {
  r <- all_summary[i, ]
  cat(sprintf("%-22s %4d %4d %4d %4d %4d %6.2f %6.2f %6.2f %6.4f %6.4f %6.4f\n",
    r$set, r$n_total, r$n_detected, r$n_sig_Ctl, r$n_sig_IR2, r$n_sig_IR6,
    r$meanZ_Ctl, r$meanZ_IR2, r$meanZ_IR6, r$p_Ctl, r$p_IR2, r$p_IR6))
}

cat("\n[05] Significant sets (p<0.05):\n")
for (i in seq_len(nrow(all_summary))) {
  r <- all_summary[i, ]
  sig <- which(c(r$p_Ctl, r$p_IR2, r$p_IR6) < 0.05)
  if (length(sig) > 0)
    cat(sprintf("  %s: %s\n", r$set, paste(CONDITIONS[sig], collapse=", ")))
}

cat("===== 步骤05 完成 =====\n")
