# A549 IMMT KO — 步骤07: 辐射时间动态分析
source("A549_IMMT_RAD_00_shared_functions.R")

sig_df <- read.csv(file.path(RESULT_DIR, "IMMT_RAD_04_significant_genes.csv"), stringsAsFactors = FALSE)

sig_in_any <- sig_df$sig_standard_Control | sig_df$sig_standard_IR_2h | sig_df$sig_standard_IR_6h
time_df <- sig_df[sig_in_any, ]
z_mat <- as.matrix(time_df[, c("Z_Control", "Z_IR_2h", "Z_IR_6h")])
colnames(z_mat) <- c("0h", "2h", "6h")

# Dynamic patterns
time_df$peak <- apply(z_mat, 1, function(x) colnames(z_mat)[which.max(abs(x))])
time_df$z_range <- apply(abs(z_mat), 1, max) - apply(abs(z_mat), 1, min)

time_df$trend <- apply(z_mat, 1, function(x) {
  za <- abs(x)
  if (za["2h"] > za["0h"] * 1.3 && za["6h"] > za["0h"] * 1.3) return("Increasing")
  if (za["2h"] < za["0h"] * 0.7 && za["6h"] < za["0h"] * 0.7) return("Decreasing")
  if (za["2h"] > za["0h"] * 1.3 && za["6h"] < za["2h"] * 0.7) return("Transient_2h")
  if (za["6h"] > za["2h"] * 1.3) return("Late_rising_6h")
  return("Stable")
})

# Radiation-induced
rad_induced <- time_df$gene[!time_df$sig_standard_Control &
  (time_df$sig_standard_IR_2h | time_df$sig_standard_IR_6h)]

cat(sprintf("[07] Genes sig in >=1 condition: %d\n", nrow(time_df)))
cat(sprintf("  Peak: 0h=%d 2h=%d 6h=%d\n",
  sum(time_df$peak=="0h"), sum(time_df$peak=="2h"), sum(time_df$peak=="6h")))
cat(sprintf("  Trends: %s\n", paste(names(table(time_df$trend)), collapse=" ")))
cat(sprintf("  Radiation-induced (only after IR): %d\n", length(rad_induced)))

write.csv(time_df, file.path(RESULT_DIR, "IMMT_RAD_07_time_dynamic.csv"), row.names = FALSE)

# IMMT self-effect over time
immt_row <- sig_df[sig_df$gene == PARAMS$target, ]
cat(sprintf("\n[07] IMMT self-Z: Ctrl=%.2f IR2h=%.2f IR6h=%.2f\n",
  immt_row$Z_Control, immt_row$Z_IR_2h, immt_row$Z_IR_6h))
cat("===== 步骤07 完成 =====\n")
