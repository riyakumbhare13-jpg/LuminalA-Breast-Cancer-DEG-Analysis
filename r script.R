folder <- "C:/Users/Riya/OneDrive/Desktop/fasta-sequence-analyzer/data/task 04"
list.files(folder)
# Load expression matrix and metadata
expression <- read.csv(
file.path(folder, "LuminalA_TPM_matrix.csv"),
check.names = FALSE
)
metadata <- read.csv(
file.path(folder, "LuminalA_sample_metadata.csv"),
stringsAsFactors = FALSE
)
# Check dimensions
cat("Expression matrix:", dim(expression), "\n")
cat("Metadata:", dim(metadata), "\n")
# Check sample groups
print(table(metadata$Group))
# Check patient pairing
cat("Unique patients:", length(unique(metadata$Patient_ID)), "\n")
# Check sample names
head(metadata)
# 1. Prepare sample metadata
metadata$Patient_ID <- factor(metadata$Patient_ID)
metadata$Group <- factor(
ifelse(metadata$Group == "Luminal A", "LuminalA", "Normal"),
levels = c("Normal", "LuminalA")
)
# 2. Verify sample matching
stopifnot(all(metadata$Sample %in% colnames(expression)))
# 3. Extract TPM values in metadata order
tpm <- as.matrix(expression[, metadata$Sample])
storage.mode(tpm) <- "numeric"
rownames(tpm) <- expression$gene_id
# 4. Filter low-expression genes
keep <- rowSums(tpm >= 1) >= 29
tpm_filtered <- tpm[keep, ]
cat("Genes before filtering:", nrow(tpm), "\n")
cat("Genes after filtering:", nrow(tpm_filtered), "\n")
# 5. Log2 transformation
log_tpm <- log2(tpm_filtered + 1)
# 6. Create paired statistical design
design <- model.matrix(
~ Patient_ID + Group,
data = metadata
)
# 7. Fit limma model
fit <- lmFit(log_tpm, design)
library(limma)
fit <- lmFit(log_tpm, design)
fit <- eBayes(fit)
# Check model coefficient names
colnames(design)
# Extract results: Luminal A tumour vs Normal
results <- topTable(
fit,
coef = "GroupLuminalA",
number = Inf,
adjust.method = "BH",
sort.by = "P"
)
# Add gene IDs and gene names
results$gene_id <- rownames(results)
results$gene_name <- expression$gene_name[
match(results$gene_id, expression$gene_id)
]
# Identify significant genes
results$Significant <- results$adj.P.Val < 0.05
# Save complete results
write.csv(
results,
file.path(folder, "LuminalA_differential_expression.csv"),
row.names = FALSE
)
# Print summary
cat("Genes tested:", nrow(results), "\n")
cat("Significant genes (FDR < 0.05):",
sum(results$Significant, na.rm = TRUE), "\n")
cat("Results saved successfully!\n")
# Count upregulated and downregulated genes
significant <- results[results$adj.P.Val < 0.05, ]
cat("Significant genes:", nrow(significant), "\n")
cat("Upregulated in tumour:",
sum(significant$logFC > 0), "\n")
cat("Downregulated in tumour:",
sum(significant$logFC < 0), "\n")
# Display top 20 significant genes
top20 <- head(
significant[, c("gene_id", "gene_name",
"logFC", "P.Value", "adj.P.Val")],
20
)
print(top20)
# Count upregulated and downregulated genes
cat("Upregulated:",
sum(results$adj.P.Val < 0.05 & results$logFC > 0), "\n")
cat("Downregulated:",
sum(results$adj.P.Val < 0.05 & results$logFC < 0), "\n")
# Count genes with at least 2-fold change
cat("Significant genes with |logFC| > 1:",
sum(results$adj.P.Val < 0.05 &
abs(results$logFC) > 1), "\n")
# Check model residual degrees of freedom
cat("Residual degrees of freedom:",
fit$df.residual[1], "\n")
# Check expression values
summary(as.vector(log_tpm))
# Refit the model with mean-variance trend correction
fit_trend <- lmFit(log_tpm, design)
fit_trend <- eBayes(
fit_trend,
trend = TRUE,
robust = TRUE
)
# Extract trend-corrected results
results_trend <- topTable(
fit_trend,
coef = "GroupLuminalA",
number = Inf,
adjust.method = "BH",
sort.by = "P"
)
# Count significant genes
cat("Original significant genes:",
sum(results$adj.P.Val < 0.05), "\n")
cat("Trend-corrected significant genes:",
sum(results_trend$adj.P.Val < 0.05), "\n")
# Calculate overlap
original_sig <- rownames(results)[results$adj.P.Val < 0.05]
trend_sig <- rownames(results_trend)[
results_trend$adj.P.Val < 0.05
]
cat("Genes significant in both analyses:",
length(intersect(original_sig, trend_sig)), "\n")
library(ggplot2)
results$Significance <- "Not significant"
results$Significance[
results$adj.P.Val < 0.05 & results$logFC > 0
] <- "Upregulated"
results$Significance[
results$adj.P.Val < 0.05 & results$logFC < 0
] <- "Downregulated"
volcano <- ggplot(
results,
aes(x = logFC, y = -log10(adj.P.Val),
color = Significance)
) +
geom_point(alpha = 0.6, size = 1) +
scale_color_manual(values = c(
"Upregulated" = "red",
"Downregulated" = "blue",
"Not significant" = "grey"
)) +
theme_minimal() +
labs(
title = "Luminal A Breast Cancer: Differential Expression",
x = "Log2 Fold Change",
y = "-Log10 Adjusted P-value"
)
print(volcano)
ggsave(
file.path(folder, "LuminalA_volcano_plot.png"),
volcano,
width = 9,
height = 7,
dpi = 300
)
library(pheatmap)
# Select top 30 genes by adjusted p-value
top_genes <- head(
results[order(results$adj.P.Val), "gene_id"],
30
)
# Extract expression values
heatmap_data <- log_tpm[
top_genes,
metadata$Sample
]
# Prepare sample annotations
annotation_col <- data.frame(
Group = metadata$Group
)
rownames(annotation_col) <- metadata$Sample
# Generate heatmap
heatmap_plot <- pheatmap(
heatmap_data,
scale = "row",
cluster_rows = TRUE,
cluster_cols = FALSE,
annotation_col = annotation_col,
show_colnames = FALSE,
fontsize_row = 8,
main = "Top 30 Differentially Expressed Genes"
)
# Save high-resolution image
png(
file.path(folder, "LuminalA_top30_heatmap.png"),
width = 2400,
height = 1800,
res = 300
)
pheatmap(
heatmap_data,
scale = "row",
cluster_rows = TRUE,
cluster_cols = FALSE,
annotation_col = annotation_col,
show_colnames = FALSE,
fontsize_row = 8,
main = "Top 30 Differentially Expressed Genes"
)
dev.off()
cat("Heatmap saved successfully!\n")
# Check how many samples cluster by group
table(metadata$Group)
# Check the first few genes in the heatmap
head(rownames(heatmap_data))
# Map Ensembl IDs to gene names
gene_annotation <- expression[
match(rownames(heatmap_data), expression$gene_id),
c("gene_id", "gene_name")
]
# Display the top 30 genes with readable names
print(gene_annotation, row.names = FALSE)
# Save annotation table
write.csv(
gene_annotation,
file.path(folder, "Top30_gene_annotation.csv"),
row.names = FALSE
)
gene_annotation$logFC <- results$logFC[
match(gene_annotation$gene_id, results$gene_id)
]
gene_annotation$adj.P.Val <- results$adj.P.Val[
match(gene_annotation$gene_id, results$gene_id)
]
gene_annotation$Direction <- ifelse(
gene_annotation$logFC > 0,
"Upregulated in tumour",
"Downregulated in tumour"
)
print(gene_annotation, row.names = FALSE)
write.csv(
gene_annotation,
file.path(folder, "Top30_gene_annotation_with_statistics.csv"),
row.names = FALSE
)
# Significant genes
sig_genes <- results[
!is.na(results$adj.P.Val) & results$adj.P.Val < 0.05,
]
# Background genes
background_genes <- results$gene_id
# Remove missing and duplicate IDs
sig_genes <- unique(na.omit(sig_genes$gene_id))
background_genes <- unique(na.omit(background_genes))
# Check gene lists
cat("Significant genes:", length(sig_genes), "\n")
cat("Background genes:", length(background_genes), "\n")
cat("Significant genes in background:",
sum(sig_genes %in% background_genes), "\n")
# Check Ensembl ID format
head(sig_genes)
if (!requireNamespace("BiocManager", quietly = TRUE)) {
install.packages("BiocManager")
}
BiocManager::install(
c("clusterProfiler", "org.Hs.eg.db"),
ask = FALSE,
update = FALSE
)
library(clusterProfiler)
BiocManager::install(
"AnnotationDbi",
ask = FALSE,
update = FALSE,
type = "binary"
)
options(repos = BiocManager::repositories())
BiocManager::install(
"AnnotationDbi",
ask = FALSE,
update = FALSE
)
"AnnotationDbi" %in% rownames(installed.packages())
library(AnnotationDbi)
# 1. Model structure
cat("Samples:", ncol(log_tpm), "\n")
cat("Patients:", length(unique(metadata$Patient_ID)), "\n")
cat("Design matrix rank:", qr(design)$rank, "\n")
cat("Design matrix columns:", ncol(design), "\n")
cat("Residual degrees of freedom:", fit$df.residual[1], "\n")
# 2. Differential expression summary
cat("Genes tested:", nrow(results), "\n")
cat("FDR < 0.05:", sum(results$adj.P.Val < 0.05), "\n")
cat("Upregulated:", sum(
results$adj.P.Val < 0.05 & results$logFC > 0
), "\n")
cat("Downregulated:", sum(
results$adj.P.Val < 0.05 & results$logFC < 0
), "\n")
# 3. P-value distribution
hist(
results$P.Value,
breaks = 50,
main = "Distribution of Raw P-values",
xlab = "P-value"
)
# 4. Log fold-change distribution
hist(
results$logFC,
breaks = 50,
main = "Distribution of Log2 Expression Differences",
xlab = "LogFC"
)
# 5. Check sample metadata
print(table(metadata$Group))
print(table(metadata$Patient_ID, metadata$Group))
# 6. Check model design
print(colnames(design))
print(qr(design)$rank)
# Raw p-value distribution
cat("\nP-value summary:\n")
print(summary(results$P.Value))
cat("\nP-value histogram counts:\n")
print(hist(
results$P.Value,
breaks = seq(0, 1, by = 0.05),
plot = FALSE
)$counts)
# LogFC distribution
cat("\nLogFC summary:\n")
print(summary(results$logFC))
# Distribution of absolute logFC
cat("\nAbsolute LogFC summary:\n")
print(summary(abs(results$logFC)))
# Proportion with substantial expression changes
cat("\nGenes with |logFC| > 1:\n")
print(sum(
results$adj.P.Val < 0.05 &
abs(results$logFC) > 1
))
png("LuminalA_top30_heatmap.png",
width = 2400, height = 2800, res = 300)
pheatmap::pheatmap(
log_tpm[rownames(log_tpm) %in%
head(rownames(LuminalA_differential_expression), 30), ],
scale = "row",
show_rownames = TRUE,
show_colnames = FALSE,
main = "Top 30 Differentially Expressed Genes"
)
results <- read.csv("LuminalA_differential_expression.csv",
check.names = FALSE)
getwd()
ls()
top30 <- head(results[order(results$adj.P.Val), ], 30)
genes <- top30$gene_id
heatmap_data <- log_tpm[
match(genes, rownames(log_tpm), nomatch = 0) |> (\(x) x[x > 0])(),
,
drop = FALSE
]
png("LuminalA_top30_heatmap.png",
width = 2400, height = 2800, res = 300)
pheatmap::pheatmap(
heatmap_data,
scale = "row",
show_rownames = TRUE,
show_colnames = FALSE,
main = "Top 30 Differentially Expressed Genes"
)
dev.off()
getwd()
list.files(pattern = "heatmap")
file.exists("LuminalA_top30_heatmap.png")
shell.exec(normalizePath("LuminalA_top30_heatmap.png"))
savehistory("~/r script.Rhistory")
