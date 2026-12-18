#!/usr/bin/env Rscript
# Genome-wide sensitivity analyses omitting the RUVSeq unwanted-variation factor (W_1)
# and non-overlapping 23-gene human amelogenesis imperfecta (PanelApp) enrichment check.
#
# Usage:
#   Rscript --vanilla run_w1_and_ai_sensitivity.R \
#       <DESeq2_Processing.Rdata> \
#       <Supplementary_Data_S3.xlsx|csv> \
#       <Supplementary_Data_S4.csv> \
#       <out_Data_S11.csv>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript --vanilla run_w1_and_ai_sensitivity.R <DESeq2_Processing.Rdata> <Supplementary_Data_S3.xlsx|csv> <Supplementary_Data_S4.csv> <out_Data_S11.csv>")
}
rdata_path <- args[1]
s3_path <- args[2]
s4_path <- args[3]
out_csv <- args[4]

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

# Load archived DESeq2 objects directly without loading DESeq2 or refitting
e <- new.env()
load(rdata_path, envir = e)
if (!exists("DEGs_dds", envir = e) || !exists("DEGs_Out_TPM", envir = e)) {
  stop("Expected DEGs_dds and DEGs_Out_TPM inside DESeq2_Processing.Rdata.")
}
dds <- e$DEGs_dds
al <- attr(attr(attr(dds, "assays"), "data"), "listData")
cts <- al$counts
lengths <- al$avgTxLength
cd <- attr(attr(dds, "colData"), "listData")
samples <- colnames(cts)
ids <- rownames(cts)

# Read Supplementary Data S3 (.xlsx or .csv)
if (grepl("\\.xlsx$", s3_path, ignore.case = TRUE)) {
  suppressPackageStartupMessages(library(readxl))
  s3 <- as.data.frame(readxl::read_excel(s3_path, sheet = "All genes"))
} else {
  s3 <- read.csv(s3_path, stringsAsFactors = FALSE)
}
id_col <- intersect(c("ensembl_gene_id", "gene_id"), names(s3))[1]
sym_col <- intersect(c("gene", "gene_symbol"), names(s3))[1]
if (is.na(id_col) || is.na(sym_col)) {
  stop("Supplementary Data S3 must contain ensembl_gene_id (or gene_id) and gene (or gene_symbol).")
}
s3_norm <- data.frame(
  ensembl_gene_id = as.character(s3[[id_col]]),
  gene = as.character(s3[[sym_col]]),
  DESeq2_W1_log2FC = as.numeric(s3$log2FoldChange),
  DESeq2_W1_padj = as.numeric(s3$padj),
  stringsAsFactors = FALSE
)

s4 <- read.csv(s4_path, stringsAsFactors = FALSE)
s4_sym_col <- intersect(c("mouse_gene_symbol", "mouse_ortholog"), names(s4))[1]
if (is.na(s4_sym_col)) {
  stop("Supplementary Data S4 must contain mouse_gene_symbol (or mouse_ortholog).")
}

# Length-normalized count matrix (matching edgeR effective-length offset scaling)
nm_len <- lengths / exp(rowMeans(log(lengths)))
cts_length_norm <- cts / nm_len

group <- factor(as.character(cd$RUV_x), levels = c("CON", "dcKO"))
w1 <- as.numeric(cd$W_1)
design_w1 <- model.matrix(~ w1 + group)
design_geno <- model.matrix(~ group)

# 1. Length-offset edgeR GLM-LRT
fit_edger <- function(counts_mat, length_mat, design, coef_idx) {
  nm <- length_mat / exp(rowMeans(log(length_mat)))
  o <- log(calcNormFactors(counts_mat / nm)) + log(colSums(counts_mat / nm))
  y <- DGEList(counts_mat)
  y <- scaleOffset(y, t(t(log(nm)) + o))
  y <- estimateDisp(y, design)
  fit <- glmFit(y, design)
  lrt <- glmLRT(fit, coef = coef_idx)
  tab <- lrt$table
  tab$FDR <- p.adjust(tab$PValue, method = "BH")
  tab$ensembl_gene_id <- rownames(tab)
  tab
}

# 2. TMM + limma-voom on effective-length-normalized counts
fit_voom <- function(norm_counts, design, coef_idx) {
  y <- calcNormFactors(DGEList(norm_counts), method = "TMM")
  v <- voom(y, design, plot = FALSE)
  fit <- eBayes(lmFit(v, design))
  tab <- topTable(fit, coef = coef_idx, number = Inf, sort.by = "none")
  tab$ensembl_gene_id <- rownames(tab)
  tab
}

tab_e_w1 <- fit_edger(cts, lengths, design_w1, coef_idx = 3)
tab_e_geno <- fit_edger(cts, lengths, design_geno, coef_idx = 2)
tab_v_w1 <- fit_voom(cts_length_norm, design_w1, coef_idx = 3)
tab_v_geno <- fit_voom(cts_length_norm, design_geno, coef_idx = 2)

idx_ew <- match(s3_norm$ensembl_gene_id, tab_e_w1$ensembl_gene_id)
idx_eg <- match(s3_norm$ensembl_gene_id, tab_e_geno$ensembl_gene_id)
idx_vw <- match(s3_norm$ensembl_gene_id, tab_v_w1$ensembl_gene_id)
idx_vg <- match(s3_norm$ensembl_gene_id, tab_v_geno$ensembl_gene_id)

merged <- data.frame(
  ensembl_gene_id = s3_norm$ensembl_gene_id,
  gene = s3_norm$gene,
  DESeq2_W1_log2FC = s3_norm$DESeq2_W1_log2FC,
  DESeq2_W1_padj = s3_norm$DESeq2_W1_padj,
  edgeR_W1_log2FC = tab_e_w1$logFC[idx_ew],
  edgeR_W1_FDR = tab_e_w1$FDR[idx_ew],
  edgeR_geno_log2FC = tab_e_geno$logFC[idx_eg],
  edgeR_geno_FDR = tab_e_geno$FDR[idx_eg],
  voom_W1_log2FC = tab_v_w1$logFC[idx_vw],
  voom_W1_FDR = tab_v_w1$adj.P.Val[idx_vw],
  voom_geno_log2FC = tab_v_geno$logFC[idx_vg],
  voom_geno_FDR = tab_v_geno$adj.P.Val[idx_vg],
  stringsAsFactors = FALSE
)
merged <- merged[order(merged$ensembl_gene_id), ]

write.csv(merged, out_csv, row.names = FALSE)
cat(sprintf("Wrote %d genes to %s\n", nrow(merged), out_csv))
cat(sprintf("Genome-wide log2FC Pearson r (omitting W_1): edgeR=%.4f, limma-voom=%.4f\n",
            cor(merged$DESeq2_W1_log2FC, merged$edgeR_geno_log2FC, use = "complete.obs"),
            cor(merged$DESeq2_W1_log2FC, merged$voom_geno_log2FC, use = "complete.obs")))

deg <- merged[!is.na(merged$DESeq2_W1_padj) & merged$DESeq2_W1_padj < 0.05 & abs(merged$DESeq2_W1_log2FC) > 1, ]
cat(sprintf("Primary thresholded genes (n=%d): edgeR sign=%d/%d (FDR<0.05: %d), voom sign=%d/%d (FDR<0.05: %d)\n",
            nrow(deg),
            sum(sign(deg$DESeq2_W1_log2FC) == sign(deg$edgeR_geno_log2FC)), nrow(deg),
            sum(deg$edgeR_geno_FDR < 0.05, na.rm = TRUE),
            sum(sign(deg$DESeq2_W1_log2FC) == sign(deg$voom_geno_log2FC)), nrow(deg),
            sum(deg$voom_geno_FDR < 0.05, na.rm = TRUE)))

# Directional AI-panel Fisher enrichment helper (excluding overlapping AI genes from universe when specified)
run_fisher <- function(df, lfc_col, fdr_col, ai_syms, label, exclude_syms = character(0)) {
  sig <- df[!is.na(df[[fdr_col]]) & df[[fdr_col]] < 0.05 & !(df$gene %in% exclude_syms), ]
  in_ai <- sig$gene %in% ai_syms
  down <- sig[[lfc_col]] < 0
  a <- sum(in_ai & down); b <- sum(in_ai & !down)
  c <- sum(!in_ai & down); d <- sum(!in_ai & !down)
  ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE), alternative = "greater")
  ft2 <- fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE))
  cat(sprintf("  %-26s down=%2d up=%2d OR=%.2f one-sided P=%.4f 95%%CI=[%.2f, %.2f]\n",
              label, a, b, (a * d) / (b * c), ft$p.value, ft2$conf.int[1], ft2$conf.int[2]))
}

all_ai <- unique(as.character(s4[[s4_sym_col]]))
is_overlap <- tolower(trimws(as.character(s4$overlaps_ameloblast_differentiation_set))) %in% c("yes", "true", "1")
ov_ai <- unique(as.character(s4[[s4_sym_col]][is_overlap]))
non_ov_ai <- unique(as.character(s4[[s4_sym_col]][!is_overlap]))
cat(sprintf("AI-panel directional down-enrichment checks (all=%d, non-overlapping=%d):\n", length(all_ai), length(non_ov_ai)))
run_fisher(merged, "DESeq2_W1_log2FC", "DESeq2_W1_padj", all_ai, "DESeq2(W1) all 31")
run_fisher(merged, "DESeq2_W1_log2FC", "DESeq2_W1_padj", non_ov_ai, "DESeq2(W1) non-overlap 23", ov_ai)
run_fisher(merged, "edgeR_geno_log2FC", "edgeR_geno_FDR", all_ai, "edgeR(geno) all 31")
run_fisher(merged, "edgeR_geno_log2FC", "edgeR_geno_FDR", non_ov_ai, "edgeR(geno) non-overlap 23", ov_ai)
run_fisher(merged, "voom_geno_log2FC", "voom_geno_FDR", all_ai, "voom(geno) all 31")
run_fisher(merged, "voom_geno_log2FC", "voom_geno_FDR", non_ov_ai, "voom(geno) non-overlap 23", ov_ai)
