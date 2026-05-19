# A549 IMMT KO — 补全图表
source("A549_IMMT_RAD_00_shared_functions.R")
suppressPackageStartupMessages({library(ggplot2); library(ggrepel); library(pheatmap); library(gridExtra)})

sig_df <- read.csv(file.path(RESULT_DIR, "IMMT_RAD_04_significant_genes.csv"), stringsAsFactors = FALSE)
gs_df  <- read.csv(file.path(RESULT_DIR, "IMMT_RAD_05_set_summary.csv"), stringsAsFactors = FALSE)
# KEGG may not exist (API timeout); load if available
kegg_c <- tryCatch(read.csv(file.path(RESULT_DIR, "IMMT_RAD_06_kegg_Control.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
kegg_2 <- tryCatch(read.csv(file.path(RESULT_DIR, "IMMT_RAD_06_kegg_IR_2h.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
kegg_6 <- tryCatch(read.csv(file.path(RESULT_DIR, "IMMT_RAD_06_kegg_IR_6h.csv"), stringsAsFactors = FALSE), error = function(e) NULL)

sig_ctl <- sig_df[sig_df$sig_standard_Control, ]; sig_i2 <- sig_df[sig_df$sig_standard_IR_2h, ]; sig_i6 <- sig_df[sig_df$sig_standard_IR_6h, ]
shared_all <- Reduce(intersect, list(sig_ctl$gene, sig_i2$gene, sig_i6$gene))

cat(sprintf("Sig: Ctl=%d IR2=%d IR6=%d Shared3=%d\n", nrow(sig_ctl), nrow(sig_i2), nrow(sig_i6), length(shared_all)))

# ── F7: 瀑布图 ×3 (并排) ──
plot_waterfall <- function(sig, z_col, title, fill_col) {
  top <- head(sig[order(-abs(sig[[z_col]])), ], 20)
  top$gene <- factor(top$gene, levels = rev(top$gene))
  ggplot(top, aes(x = gene, y = .data[[z_col]], fill = .data[[z_col]] > 0)) +
    geom_col(width = 0.7) + coord_flip() + geom_hline(yintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = c("TRUE"=fill_col, "FALSE"="grey70"), guide = "none") +
    labs(title = title, x = "", y = "Z-score") + theme_minimal(11)
}
pw1 <- plot_waterfall(sig_ctl, "Z_Control", "Control (NB)", PALETTE["Control"])
pw2 <- plot_waterfall(sig_i2, "Z_IR_2h", "IR_2h (CC)", PALETTE["IR_2h"])
pw3 <- plot_waterfall(sig_i6, "Z_IR_6h", "IR_6h (CD)", PALETTE["IR_6h"])
png(file.path(RESULT_DIR, "IMMT_RAD_F7_waterfalls.png"), width = 18, height = 7, units = "in", res = 150)
grid.arrange(pw1, pw2, pw3, nrow = 1)
dev.off()

# ── F8: IMMT 自身 Z 随时间变化 ──
immt_z <- data.frame(
  Time = factor(c("0h (Control)", "2h", "6h"), levels = c("0h (Control)", "2h", "6h")),
  Z = c(sig_df$Z_Control[sig_df$gene=="IMMT"], sig_df$Z_IR_2h[sig_df$gene=="IMMT"], sig_df$Z_IR_6h[sig_df$gene=="IMMT"])
)
p_self <- ggplot(immt_z, aes(x = Time, y = Z, group = 1)) +
  geom_line(color = "#00A896", linewidth = 1.5) + geom_point(size = 5, color = "#00A896") +
  geom_text(aes(label = sprintf("%.2f", Z)), vjust = -1.5, size = 5, fontface = "bold") +
  ylim(min(immt_z$Z) - 0.5, max(immt_z$Z) + 0.5) +
  labs(title = "IMMT Self Z-score Over Radiation Time", x = "", y = "Z-score") +
  theme_minimal(14)
ggsave(file.path(RESULT_DIR, "IMMT_RAD_F8_IMMT_self_Z.png"), p_self, width = 7, height = 5, dpi = 150)

# ── F9: 3-way Z 对比散点矩阵 ──
p_all <- sig_df
p_all$cat <- "Not sig"
p_all$cat[p_all$gene %in% shared_all] <- "All 3 shared"
p_all$cat[!(p_all$gene %in% shared_all) & p_all$sig_standard_Control] <- "Ctl only"
p_all$cat[!(p_all$gene %in% shared_all) & p_all$sig_standard_IR_2h] <- "IR2h only"
p_all$cat[!(p_all$gene %in% shared_all) & p_all$sig_standard_IR_6h] <- "IR6h only"
top30 <- unique(c(head(sig_ctl$gene[order(-abs(sig_ctl$Z_Control))], 10),
                  head(sig_i2$gene[order(-abs(sig_i2$Z_IR_2h))], 10),
                  head(sig_i6$gene[order(-abs(sig_i6$Z_IR_6h))], 10)))
p_all$label <- ifelse(p_all$gene %in% top30, p_all$gene, "")

cols9 <- c("All 3 shared"="#D64045", "Ctl only"="#2E86AB", "IR2h only"="#E67E22", "IR6h only"="#A23B72", "Not sig"="grey85")
p9 <- ggplot(p_all, aes(x = Z_Control, y = Z_IR_2h, color = cat)) +
  geom_point(alpha = 0.5, size = 2) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = label), size = 3, max.overlaps = 30, color = "grey20") +
  scale_color_manual(values = cols9[names(cols9) %in% unique(p_all$cat)]) +
  labs(title = "IMMT KO: Control vs IR_2h", x = "Z Control", y = "Z IR_2h") +
  theme_minimal(14) + theme(legend.position = "bottom")
p1 <- last_plot()

ggplot(p_all, aes(x = Z_IR_2h, y = Z_IR_6h, color = cat)) +
  geom_point(alpha = 0.5, size = 2) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = label), size = 3, max.overlaps = 30, color = "grey20") +
  scale_color_manual(values = cols9[names(cols9) %in% unique(p_all$cat)]) +
  labs(title = "IMMT KO: IR_2h vs IR_6h", x = "Z IR_2h", y = "Z IR_6h") +
  theme_minimal(14) + theme(legend.position = "bottom")
ggsave(file.path(RESULT_DIR, "IMMT_RAD_F9_zscore_IR2h_vs_IR6h.png"), p9, width = 9, height = 8, dpi = 150)

# ── F10: GO BP 富集点图 (3条件对比) ──
go_files <- list.files(RESULT_DIR, pattern = "go_BP_(Control|IR_2h|IR_6h)\\.csv", full.names = TRUE)
go_all <- do.call(rbind, lapply(go_files, function(f) {
  df <- read.csv(f, stringsAsFactors = FALSE)
  cond <- gsub(".*go_BP_|\\..*", "", basename(f))
  df$Condition <- cond; df[1:min(8, nrow(df)), ]
}))
go_all$Description <- factor(go_all$Description, levels = rev(unique(go_all$Description)))
p10 <- ggplot(go_all, aes(x = Condition, y = Description, size = Count, color = p.adjust)) +
  geom_point() + scale_color_gradient(low = "#D64045", high = "#2E86AB", name = "p.adj") +
  scale_size_continuous(range = c(3, 12)) +
  labs(title = "GO BP Top8: IMMT KO Across Radiation Conditions", x = "", y = "") +
  theme_minimal(12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(RESULT_DIR, "IMMT_RAD_F10_GO_BP_dotplot.png"), p10, width = 14, height = 8, dpi = 150)

# ── F11: KEGG 通路对比 (if available) ──
if (!is.null(kegg_c) && !is.null(kegg_2) && !is.null(kegg_6)) {
kegg_all <- rbind(
  cbind(kegg_c[1:min(5,nrow(kegg_c)), c("Description","p.adjust","Count")], Condition = "Control"),
  cbind(kegg_2[1:min(5,nrow(kegg_2)), c("Description","p.adjust","Count")], Condition = "IR_2h"),
  cbind(kegg_6[1:min(5,nrow(kegg_6)), c("Description","p.adjust","Count")], Condition = "IR_6h")
)
kegg_all$Description <- factor(kegg_all$Description, levels = rev(unique(kegg_all$Description)))
p11 <- ggplot(kegg_all, aes(x = Condition, y = Description, size = Count, color = p.adjust)) +
  geom_point() + scale_color_gradient(low = "#D64045", high = "#2E86AB", name = "p.adj") +
  scale_size_continuous(range = c(3, 12)) +
  labs(title = "KEGG Pathways: IMMT KO", x = "", y = "") +
  theme_minimal(12)
ggsave(file.path(RESULT_DIR, "IMMT_RAD_F11_KEGG_dotplot.png"), p11, width = 10, height = 6, dpi = 150)
cat("  F11: KEGG dotplot saved\n")
}

# ── F12: 基因集 ΔZ 辐射变化 ──
gs_df$dZ_IR2 <- gs_df$meanZ_IR2 - gs_df$meanZ_Ctl
gs_df$dZ_IR6 <- gs_df$meanZ_IR6 - gs_df$meanZ_Ctl
gs_long <- data.frame(
  Set = rep(gs_df$set, 2),
  Time = rep(c("IR_2h - Control", "IR_6h - Control"), each = nrow(gs_df)),
  Delta = c(gs_df$dZ_IR2, gs_df$dZ_IR6)
)
gs_long$Set <- factor(gs_long$Set, levels = gs_df$set[order(gs_df$dZ_IR6)])
p12 <- ggplot(gs_long, aes(x = Set, y = Delta, fill = Time)) +
  geom_col(position = "dodge", width = 0.6, alpha = 0.9) + coord_flip() +
  geom_hline(yintercept = 0, linewidth = 0.5) +
  scale_fill_manual(values = c("IR_2h - Control"="#E67E22", "IR_6h - Control"="#D64045")) +
  labs(title = "IMMT KO: Gene Set |Z| Change After Radiation", x = "", y = "Δ Mean |Z|") +
  theme_minimal(12) + theme(legend.position = "bottom")
ggsave(file.path(RESULT_DIR, "IMMT_RAD_F12_gene_set_delta.png"), p12, width = 9, height = 5, dpi = 150)

# ── F13: 时间轨迹图 (Top 30 动态基因) ──
time_df <- read.csv(file.path(RESULT_DIR, "IMMT_RAD_07_time_dynamic.csv"), stringsAsFactors = FALSE)
top_dyn <- head(time_df[order(-time_df$z_range), ], 30)
traj_long <- do.call(rbind, lapply(1:nrow(top_dyn), function(i) {
  r <- top_dyn[i, ]
  data.frame(gene = r$gene, Time = factor(c("0h","2h","6h"), levels = c("0h","2h","6h")),
             Z = c(r$Z_Control, r$Z_IR_2h, r$Z_IR_6h), trend = r$trend)
}))
p13 <- ggplot(traj_long, aes(x = Time, y = Z, group = gene, color = trend)) +
  geom_line(linewidth = 0.6, alpha = 0.7) + geom_point(size = 1.2) +
  geom_text_repel(data = subset(traj_long, Time == "6h"), aes(label = gene),
                  size = 2.8, nudge_x = 0.3, max.overlaps = 40) +
  scale_color_manual(values = c("Increasing"="#D64045", "Decreasing"="#2E86AB",
    "Transient_2h"="#E67E22", "Late_rising_6h"="#A23B72", "Stable"="grey60")) +
  labs(title = "Top 30 Dynamic Genes: IMMT KO Effect Across Radiation Time", x = "", y = "Z-score") +
  theme_minimal(12) + theme(legend.position = "bottom")
ggsave(file.path(RESULT_DIR, "IMMT_RAD_F13_time_trajectories.png"), p13, width = 12, height = 10, dpi = 150)

# ── F14: 完整组合总览 ──
png(file.path(RESULT_DIR, "IMMT_RAD_F14_complete_overview.png"), width = 20, height = 12, units = "in", res = 150)
grid.arrange(p1, p9, p_self, p12, p10, ncol = 3,
  layout_matrix = rbind(c(1,2,3), c(4,4,5)),
  top = grid::textGrob("A549 IMMT KO: Complete Analysis (3 Radiation Conditions)",
                        gp = grid::gpar(fontsize = 18, fontface = "bold")))
dev.off()

cat("\nAll figures generated.\n")
