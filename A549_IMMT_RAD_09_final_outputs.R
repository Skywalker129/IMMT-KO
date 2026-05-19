# A549 IMMT KO — 步骤09: 最终图表输出
source("A549_IMMT_RAD_00_shared_functions.R")
suppressPackageStartupMessages({library(ggplot2); library(ggrepel); library(pheatmap); library(gridExtra)})

cat("[09] Generating figures and tables...\n")

sig_df <- read.csv(file.path(RESULT_DIR, "IMMT_RAD_04_significant_genes.csv"), stringsAsFactors = FALSE)
gs_df  <- read.csv(file.path(RESULT_DIR, "IMMT_RAD_05_set_summary.csv"), stringsAsFactors = FALSE)

sig_ctl <- sig_df[sig_df$sig_standard_Control, ]; sig_i2 <- sig_df[sig_df$sig_standard_IR_2h, ]; sig_i6 <- sig_df[sig_df$sig_standard_IR_6h, ]
shared_all <- Reduce(intersect, list(sig_ctl$gene, sig_i2$gene, sig_i6$gene))

cat(sprintf("  Sig: Ctl=%d IR2=%d IR6=%d Shared3=%d\n", nrow(sig_ctl), nrow(sig_i2), nrow(sig_i6), length(shared_all)))

# --- F1: 3-way Z-score scatter ---
top_genes <- unique(c(head(sig_ctl$gene[order(-abs(sig_ctl$Z_Control))], 8),
                      head(sig_i2$gene[order(-abs(sig_i2$Z_IR_2h))], 8),
                      head(sig_i6$gene[order(-abs(sig_i6$Z_IR_6h))], 8)))
sig_df$cat <- "Not sig"
sig_df$cat[sig_df$gene %in% shared_all] <- "All 3 shared"
sig_df$cat[sig_df$sig_standard_Control & !sig_df$sig_standard_IR_2h & !sig_df$sig_standard_IR_6h] <- "Ctl only"
sig_df$cat[sig_df$sig_standard_IR_2h & !sig_df$sig_standard_IR_6h] <- "IR2h"
sig_df$cat[sig_df$sig_standard_IR_6h & !sig_df$sig_standard_IR_2h] <- "IR6h"
sig_df$label <- ifelse(sig_df$gene %in% top_genes, sig_df$gene, "")

cols <- c("All 3 shared"="#D64045", "Ctl only"="#2E86AB", "IR2h"="#E67E22", "IR6h"="#A23B72", "Not sig"="grey85")
p1 <- ggplot(sig_df, aes(x = Z_Control, y = Z_IR_2h, color = cat)) +
  geom_point(alpha = 0.5, size = 2) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = label), size = 3, max.overlaps = 30, color = "grey20") +
  scale_color_manual(values = cols[names(cols) %in% unique(sig_df$cat)]) +
  labs(title = "IMMT KO: Control vs IR_2h", x = "Z Control", y = "Z IR_2h") +
  theme_minimal(14) + theme(legend.position = "bottom")
ggsave(file.path(RESULT_DIR, "IMMT_RAD_F1_zscore_Ctl_vs_IR2h.png"), p1, width = 9, height = 8, dpi = 150)

p1b <- ggplot(sig_df, aes(x = Z_Control, y = Z_IR_6h, color = cat)) +
  geom_point(alpha = 0.5, size = 2) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = label), size = 3, max.overlaps = 30, color = "grey20") +
  scale_color_manual(values = cols[names(cols) %in% unique(sig_df$cat)]) +
  labs(title = "IMMT KO: Control vs IR_6h", x = "Z Control", y = "Z IR_6h") +
  theme_minimal(14) + theme(legend.position = "bottom")
ggsave(file.path(RESULT_DIR, "IMMT_RAD_F2_zscore_Ctl_vs_IR6h.png"), p1b, width = 9, height = 8, dpi = 150)

# --- F3: Condition comparison bars ---
comp_df <- data.frame(
  Metric = c("Significant Genes", "IMMT Z-score", "Mean |Z| Gene Sets"),
  Control = c(nrow(sig_ctl), sig_df$Z_Control[sig_df$gene=="IMMT"], mean(gs_df$meanZ_Ctl)),
  IR_2h   = c(nrow(sig_i2), sig_df$Z_IR_2h[sig_df$gene=="IMMT"], mean(gs_df$meanZ_IR2)),
  IR_6h   = c(nrow(sig_i6), sig_df$Z_IR_6h[sig_df$gene=="IMMT"], mean(gs_df$meanZ_IR6))
)
comp_long <- data.frame(Metric = rep(comp_df$Metric, 3),
  Condition = rep(c("Control","IR_2h","IR_6h"), each=3), Value = c(comp_df$Control, comp_df$IR_2h, comp_df$IR_6h))
p3 <- ggplot(comp_long, aes(x = Metric, y = Value, fill = Condition)) +
  geom_col(position = "dodge", width = 0.6) +
  geom_text(aes(label = sprintf("%.1f", Value), group = Condition), position = position_dodge(0.6), vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = PALETTE[CONDITIONS]) +
  labs(title = "IMMT KO: 3-Condition Summary", x = "", y = "") + theme_minimal(13) + theme(legend.position = "bottom")
ggsave(file.path(RESULT_DIR, "IMMT_RAD_F3_summary_bars.png"), p3, width = 8, height = 5, dpi = 150)

# --- F4: Gene set heatmap ---
gs_mat <- as.matrix(gs_df[, c("meanZ_Ctl", "meanZ_IR2", "meanZ_IR6")])
rownames(gs_mat) <- gs_df$set; colnames(gs_mat) <- CONDITIONS
png(file.path(RESULT_DIR, "IMMT_RAD_F4_gene_set_heatmap.png"), width = 8, height = 5, units = "in", res = 150)
pheatmap(gs_mat, cluster_rows = TRUE, cluster_cols = FALSE, main = "Mean |Z| per Gene Set",
  color = colorRampPalette(c("#F7FBFF","#F18F01","#D64045"))(100), display_numbers = TRUE, number_format = "%.2f", fontsize = 11, angle_col = 0, border_color = "white")
dev.off()

# --- F5: Enrichment p-value heatmap ---
enrich_mat <- as.matrix(gs_df[, c("p_Ctl", "p_IR2", "p_IR6")])
rownames(enrich_mat) <- gs_df$set; colnames(enrich_mat) <- CONDITIONS
logp <- -log10(enrich_mat + 1e-300); logp[logp > 10] <- 10
png(file.path(RESULT_DIR, "IMMT_RAD_F5_enrichment_heatmap.png"), width = 8, height = 5, units = "in", res = 150)
pheatmap(logp, cluster_rows = TRUE, cluster_cols = FALSE, main = "-log10(p) Enrichment",
  color = colorRampPalette(c("white","#E67E22","#D64045"))(100), display_numbers = TRUE, number_format = "%.1f", fontsize = 11, angle_col = 0, border_color = "white")
dev.off()

# --- F6: Combined overview ---
png(file.path(RESULT_DIR, "IMMT_RAD_F6_combined_overview.png"), width = 16, height = 10, units = "in", res = 150)
grid.arrange(p1, p1b, p3, ncol = 3,
  top = grid::textGrob("A549 IMMT KO: Radiation Time Course", gp = grid::gpar(fontsize = 16, fontface = "bold")))
dev.off()

# --- Tables ---
sig_export <- sig_df[sig_in_any <- sig_df$sig_standard_Control | sig_df$sig_standard_IR_2h | sig_df$sig_standard_IR_6h, ]
write.csv(sig_export, file.path(RESULT_DIR, "IMMT_RAD_Table1_significant_genes.csv"), row.names = FALSE)
write.csv(sig_df, file.path(RESULT_DIR, "IMMT_RAD_Table2_all_genes.csv"), row.names = FALSE)
write.csv(gs_df, file.path(RESULT_DIR, "IMMT_RAD_Table3_gene_set_enrichment.csv"), row.names = FALSE)

summary_table <- data.frame(
  Item = c("Dataset","Cell line","Treatment","Time points","Conditions",
           "Cells (Control)","Cells (IR_2h)","Cells (IR_6h)","HVGs","Target gene",
           "IMMT Z (Control)","IMMT Z (IR_2h)","IMMT Z (IR_6h)",
           "Sig genes (Control)","Sig genes (IR_2h)","Sig genes (IR_6h)","All 3 shared"),
  Value = c("GSE211617","A549","6 Gy γ-ray","0h / 2h / 6h",
            "A549NB(Ctrl) + A549CC(IR2h) + A549CD(IR6h)",
            as.character(NA), as.character(NA), as.character(NA), as.character(NA), "IMMT",
            sprintf("%.2f", sig_df$Z_Control[sig_df$gene=="IMMT"]),
            sprintf("%.2f", sig_df$Z_IR_2h[sig_df$gene=="IMMT"]),
            sprintf("%.2f", sig_df$Z_IR_6h[sig_df$gene=="IMMT"]),
            as.character(nrow(sig_ctl)), as.character(nrow(sig_i2)), as.character(nrow(sig_i6)),
            as.character(length(shared_all)))
)
write.csv(summary_table, file.path(RESULT_DIR, "IMMT_RAD_Table0_summary.csv"), row.names = FALSE)

cat("===== 步骤09 完成 =====\n")
