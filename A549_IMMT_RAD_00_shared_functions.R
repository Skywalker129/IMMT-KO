# ============================================================
# A549 Radiation + IMMT KO — 共享函数与常量
# ============================================================
# 实验: A549 + 6 Gy γ-ray + scRNA-seq × 3时间点 + IMMT虚拟敲除
# 数据: GSE211617 (北京放射医学研究所)
# 样本: A549NB(Ctrl) / A549CC(IR_2h) / A549CD(IR_6h)
# ============================================================

PROJECT_DIR  <- getwd()
DATA_DIR     <- file.path(PROJECT_DIR, "data")
RESULT_DIR   <- file.path(PROJECT_DIR, "results")
LUNG_PROJECT <- "../../"
IMMT_PROJECT <- "../A549_Radiation_KO"     # DIAPH3 结果 (同数据集)

for (d in c(DATA_DIR, RESULT_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# ---- 样本目录映射 ----
SAMPLE_DIRS <- list(
  Control = file.path(DATA_DIR, "Control", "A549NB_scRNA_filtered_feature_bc_matrix"),
  IR_2h   = file.path(DATA_DIR, "IR_2h",   "A549CC_scRNA_filtered_feature_bc_matrix"),
  IR_6h   = file.path(DATA_DIR, "IR_6h",   "A549CD_scRNA_filtered_feature_bc_matrix")
)

# ---- 实验条件 ----
CONDITIONS <- c("Control", "IR_2h", "IR_6h")
CONDITION_LABELS <- c(
  Control = "A549NB 对照 (纯化, 未照射)",
  IR_2h   = "A549CC 6 Gy IR 2h (纯化)",
  IR_6h   = "A549CD 6 Gy IR 6h (纯化)"
)

# ---- 颜色 ----
PALETTE <- c(
  Control = "#2E86AB", IR_2h = "#E67E22", IR_6h = "#D64045",
  WT = "#2E86AB", KO = "#D64045",
  Normal = "#2E86AB", Tumor = "#A23B72",
  DIAPH3 = "#F18F01", IMMT = "#00A896",
  Shared = "#6A4C93", NotSig = "grey85"
)

# ---- scTenifoldKnk 参数 ----
PARAMS <- list(
  n_hvg     = 2000, nc_nNet = 10, nc_nCells = 500,
  nc_nComp  = 3, td_K = 3, nCores = 4, seed = 42,
  target    = "IMMT"
)

# ---- 显著性阈值 ----
SIG_THRESHOLDS <- list(
  lenient   = list(p = 0.05, z = 0.0),
  standard  = list(p = 0.05, z = 1.0),
  stringent = list(p = 0.05, z = 1.5)
)

# ---- 线粒体/MICOS 基因集 (针对IMMT生物学) ----
MITO_GENE_SETS <- list(
  MICOS = c("IMMT", "CHCHD3", "CHCHD6", "APOO", "APOOL", "MICOS10",
            "MICOS13", "IMMP1L", "IMMP2L", "DNAJC11", "SLC25A46",
            "QIL1", "MICOS13"),
  MT_encoded = c("MT-CO1","MT-CO2","MT-CO3","MT-ND1","MT-ND2","MT-ND3",
                 "MT-ND4","MT-ND4L","MT-ND5","MT-ND6","MT-ATP6","MT-ATP8","MT-CYB"),
  OXPHOS_CI  = c("NDUFA1","NDUFA2","NDUFA3","NDUFA4","NDUFA5","NDUFA6",
                 "NDUFA7","NDUFA8","NDUFA9","NDUFA10","NDUFA11","NDUFA12",
                 "NDUFA13","NDUFB1","NDUFB2","NDUFB3","NDUFB4","NDUFB5",
                 "NDUFB6","NDUFB7","NDUFB8","NDUFB9","NDUFB10","NDUFB11",
                 "NDUFS1","NDUFS2","NDUFS3","NDUFS4","NDUFS5","NDUFS6",
                 "NDUFS7","NDUFS8","NDUFV1","NDUFV2","NDUFV3"),
  OXPHOS_CII_V = c("SDHA","SDHB","SDHC","SDHD",
                   "UQCRC1","UQCRC2","UQCRFS1","UQCRB","UQCRQ","UQCRH",
                   "UQCR10","UQCR11","CYC1",
                   "COX4I1","COX5A","COX5B","COX6A1","COX6B1","COX6C",
                   "COX7A2","COX7B","COX7C","COX8A",
                   "ATP5A1","ATP5B","ATP5C1","ATP5D","ATP5E","ATP5F1",
                   "ATP5G1","ATP5H","ATP5I","ATP5J","ATP5O","ATP5S"),
  Apoptosis = c("BCL2","BAX","BAK1","BAD","BID","BCL2L1","BCL2L11",
                "MCL1","BOK","BMF","BBC3","PMAIP1","BIK","HRK",
                "CASP3","CASP7","CASP8","CASP9","CASP2","CASP10",
                "CYCS","APAF1","DIABLO","XIAP","BIRC5","ENDOG","AIFM1",
                "HTRA2","PARP1","TP53"),
  FissionFusion = c("DNM1L","FIS1","MFF","MIEF1","MIEF2","MID49",
                     "MID51","GDAP1","MFN1","MFN2","OPA1","OMA1",
                     "YME1L1","STOML2","PHB2","PHB"),
  MitoRibosome = c("MRPL1","MRPL2","MRPL3","MRPL4","MRPL9","MRPL10",
                   "MRPL11","MRPL12","MRPL13","MRPL14","MRPL15","MRPL16",
                   "MRPL17","MRPL18","MRPL19","MRPL20","MRPL21","MRPL22",
                   "MRPL23","MRPL27","MRPL28","MRPL30","MRPL32","MRPL33",
                   "MRPL34","MRPL35","MRPL36","MRPL37","MRPL38","MRPL39",
                   "MRPS2","MRPS5","MRPS6","MRPS7","MRPS9","MRPS10",
                   "MRPS11","MRPS12","MRPS14","MRPS15","MRPS16","MRPS17",
                   "MRPS18A","MRPS18B","MRPS21","MRPS22","MRPS23","MRPS25",
                   "MRPS26","MRPS27","MRPS28","MRPS30","MRPS31","MRPS33",
                   "MRPS34","MRPS35"),
  mtDNA_maintenance = c("POLG","POLG2","TWNK","TFAM","TFB1M","TFB2M",
                         "SSBP1","MGME1","DNA2","LIG3",
                         "SLC25A4","SLC25A5","SLC25A6","VDAC1","VDAC2","VDAC3"),
  TCA_cycle = c("CS","ACO1","ACO2","IDH1","IDH2","IDH3A","IDH3B","IDH3G",
                "OGDH","DLD","DLST","SUCLA2","SUCLG1","SUCLG2",
                "SDHA","SDHB","SDHC","SDHD",
                "FH","MDH1","MDH2","PC","PCK2","PDHA1","PDHB"),
  DIAPH_family = c("DIAPH1","DIAPH2","DIAPH3","DAAM1","DAAM2",
                   "FMN1","FMN2","FMNL1","FMNL2","FMNL3","INF2","GRID2IP",
                   "RHOA","RHOB","RHOC","RAC1","RAC2","CDC42",
                   "ACTB","ACTG1","ACTG2")
)

# ---- 辅助函数 ----
find_hvgs_seurat <- function(count_matrix, n_hvg = PARAMS$n_hvg) {
  require(Seurat)
  seu <- Seurat::CreateSeuratObject(counts = count_matrix)
  seu <- Seurat::NormalizeData(seu, verbose = FALSE)
  seu <- Seurat::FindVariableFeatures(seu, nfeatures = n_hvg, verbose = FALSE)
  Seurat::VariableFeatures(seu)
}

extract_significant <- function(dr, target_gene = PARAMS$target,
                                p_threshold = 0.05, z_threshold = 0) {
  subset(dr, p.adj < p_threshold & gene != target_gene & abs(Z) > z_threshold)
}

compute_overlap <- function(sig_a, sig_b) {
  ga <- sig_a$gene; gb <- sig_b$gene
  list(shared = intersect(ga, gb),
       a_only = setdiff(ga, gb),
       b_only = setdiff(gb, ga))
}

genes_present <- function(gene_list, dr) {
  gene_list[gene_list %in% dr$gene]
}

load_diaph3_a549 <- function() {
  csv_path <- file.path(IMMT_PROJECT, "results", "A549_RAD_05_significant_genes.csv")
  if (!file.exists(csv_path)) return(NULL)
  read.csv(csv_path, stringsAsFactors = FALSE)
}

load_diaph3_patient <- function() {
  csv_path <- file.path(LUNG_PROJECT, "DIAPH3_KO_full_results.csv")
  if (!file.exists(csv_path)) return(NULL)
  read.csv(csv_path, stringsAsFactors = FALSE)
}

cat("A549_IMMT_RAD_00 loaded. Target:", PARAMS$target,
    "| Conditions:", paste(CONDITIONS, collapse=", "),
    "| Gene sets:", length(MITO_GENE_SETS), "\n")
