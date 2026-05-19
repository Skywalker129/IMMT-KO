# A549 IMMT KO — 步骤06: GO+KEGG通路富集
source("A549_IMMT_RAD_00_shared_functions.R")
suppressPackageStartupMessages({library(clusterProfiler); library(org.Hs.eg.db); library(ggplot2)})

sig_df <- read.csv(file.path(RESULT_DIR, "IMMT_RAD_04_significant_genes.csv"), stringsAsFactors = FALSE)

gene_lists <- list()
for (cond in CONDITIONS) {
  col <- sprintf("sig_standard_%s", cond)
  gene_lists[[cond]] <- sig_df$gene[sig_df[[col]]]
}

convert_ids <- function(genes, label) {
  if (length(genes) == 0) return(NULL)
  res <- tryCatch({ bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db) }, error = function(e) NULL)
  if (is.null(res) || nrow(res) == 0) { cat(sprintf("  %s: 0 mapped\n", label)); return(NULL) }
  cat(sprintf("  %s: %d/%d mapped\n", label, nrow(res), length(genes)))
  res$ENTREZID
}

cat("\n[06] Converting IDs...\n")
entrez_lists <- list()
for (nm in names(gene_lists)) entrez_lists[[nm]] <- convert_ids(gene_lists[[nm]], nm)

run_go <- function(entrez, ont, label) {
  if (is.null(entrez)) return(NULL)
  res <- enrichGO(gene = entrez, OrgDb = org.Hs.eg.db, ont = ont, pAdjustMethod = "BH",
    pvalueCutoff = 0.05, qvalueCutoff = 0.2, minGSSize = 5, maxGSSize = 500, readable = TRUE)
  if (!is.null(res) && nrow(res) > 0) {
    res <- simplify(res, cutoff = 0.7)
    write.csv(as.data.frame(res), file.path(RESULT_DIR, sprintf("IMMT_RAD_06_go_%s_%s.csv", ont, label)), row.names = FALSE)
  }
  res
}

run_kegg <- function(entrez, label) {
  if (is.null(entrez)) return(NULL)
  res <- tryCatch({
    enrichKEGG(gene = entrez, organism = "hsa", pAdjustMethod = "BH",
      pvalueCutoff = 0.05, qvalueCutoff = 0.2, minGSSize = 5, maxGSSize = 500)
  }, error = function(e) NULL)
  if (!is.null(res) && nrow(res) > 0)
    write.csv(as.data.frame(res), file.path(RESULT_DIR, sprintf("IMMT_RAD_06_kegg_%s.csv", label)), row.names = FALSE)
  res
}

cat("\n[06] GO enrichment...\n")
go_results <- list()
for (nm in names(entrez_lists))
  for (ont in c("BP", "CC", "MF"))
    go_results[[paste(ont, nm, sep = "_")]] <- run_go(entrez_lists[[nm]], ont, nm)

cat("\n[06] KEGG enrichment...\n")
kegg_results <- list()
for (nm in names(entrez_lists)) kegg_results[[nm]] <- run_kegg(entrez_lists[[nm]], nm)

# Summary
sink(file.path(RESULT_DIR, "IMMT_RAD_06_enrichment_summary.txt"))
cat("===== IMMT KO Enrichment =====\nDate:", as.character(Sys.time()), "\n\n")
for (cond in CONDITIONS) {
  cat(sprintf("═══ %s ═══\n", cond))
  for (ont in c("BP", "CC", "MF")) {
    key <- paste(ont, cond, sep = "_")
    res <- go_results[[key]]
    if (!is.null(res) && nrow(res) > 0) {
      cat(sprintf("GO-%s Top5:\n", ont))
      for (j in 1:min(5, nrow(res))) cat(sprintf("  %s (p=%.2e)\n", res$Description[j], res$p.adjust[j]))
    } else cat(sprintf("GO-%s: no enrichment\n", ont))
  }
  if (!is.null(kegg_results[[cond]]) && nrow(kegg_results[[cond]]) > 0) {
    cat("KEGG Top5:\n")
    for (j in 1:min(5, nrow(kegg_results[[cond]])))
      cat(sprintf("  %s (p=%.2e)\n", kegg_results[[cond]]$Description[j], kegg_results[[cond]]$p.adjust[j]))
  }
  cat("\n")
}
sink()
cat("===== 步骤06 完成 =====\n")
