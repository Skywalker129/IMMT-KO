# A549 IMMT KO — 步骤08: 跨实验交叉比较
# 比较: A549 IMMT vs A549 DIAPH3 vs Patient IMMT vs Patient DIAPH3
source("A549_IMMT_RAD_00_shared_functions.R")

immt_sig <- read.csv(file.path(RESULT_DIR, "IMMT_RAD_04_significant_genes.csv"), stringsAsFactors = FALSE)
dia_a549 <- load_diaph3_a549()
dia_patient <- load_diaph3_patient()

cat("[08] Cross-comparison:\n")

# 1. A549 IMMT vs A549 DIAPH3 (same cells, different genes)
if (!is.null(dia_a549)) {
  common <- intersect(immt_sig$gene, dia_a549$gene)
  cat(sprintf("  A549 IMMT vs DIAPH3: %d common genes\n", length(common)))
  merged <- data.frame(
    gene = common,
    IMMT_Ctl = immt_sig$Z_Control[match(common, immt_sig$gene)],
    IMMT_I2  = immt_sig$Z_IR_2h[match(common, immt_sig$gene)],
    IMMT_I6  = immt_sig$Z_IR_6h[match(common, immt_sig$gene)],
    DIAPH3_Ctl = dia_a549$Z_Control[match(common, dia_a549$gene)],
    DIAPH3_I2  = dia_a549$Z_IR_2h[match(common, dia_a549$gene)],
    stringsAsFactors = FALSE
  )
  for (pair in list(c("IMMT_Ctl","DIAPH3_Ctl"), c("IMMT_I2","DIAPH3_I2"))) {
    r <- cor(merged[[pair[1]]], merged[[pair[2]]], use = "complete.obs")
    cat(sprintf("    %s vs %s: r=%.3f\n", pair[1], pair[2], r))
  }
  write.csv(merged, file.path(RESULT_DIR, "IMMT_RAD_08_IMMT_vs_DIAPH3_A549.csv"), row.names = FALSE)
}

# 2. A549 IMMT vs Patient DIAPH3
if (!is.null(dia_patient)) {
  common2 <- intersect(immt_sig$gene, dia_patient$gene)
  cat(sprintf("  A549 IMMT vs Patient DIAPH3: %d common genes\n", length(common2)))
  merged2 <- data.frame(
    gene = common2,
    IMMT_Ctl = immt_sig$Z_Control[match(common2, immt_sig$gene)],
    DIAPH3_nLung = dia_patient$Z_normal[match(common2, dia_patient$gene)],
    DIAPH3_tLung = dia_patient$Z_tumor[match(common2, dia_patient$gene)],
    stringsAsFactors = FALSE
  )
  for (col in c("DIAPH3_nLung", "DIAPH3_tLung")) {
    r <- cor(merged2$IMMT_Ctl, merged2[[col]], use = "complete.obs")
    cat(sprintf("    IMMT_Ctl vs %s: r=%.3f\n", col, r))
  }
  write.csv(merged2, file.path(RESULT_DIR, "IMMT_RAD_08_IMMT_vs_DIAPH3_patient.csv"), row.names = FALSE)
}

cat("===== 步骤08 完成 =====\n")
