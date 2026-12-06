# From the project directory: Rscript Scripts/03_differential_expression.R [OUTPUT_DIR]
suppressPackageStartupMessages(library(Seurat))

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1L) args[[1L]] else "Scripts/output"
joint <- readRDS(file.path(out_dir, "02_joint_clusters.rds"))
annotation <- read.csv(file.path(out_dir, "01_gene_annotation.csv"), stringsAsFactors = FALSE)
symbols <- setNames(annotation$gene_symbol, annotation$gene_id)

DefaultAssay(joint) <- "RNA"
joint <- JoinLayers(joint, assay = "RNA")
Idents(joint) <- "seurat_clusters"

# Candidate markers from pooled cells, comparing each cluster with the rest.
markers <- data.frame()
if (nlevels(Idents(joint)) > 1L) {
  markers <- FindAllMarkers(
    joint, assay = "RNA", test.use = "wilcox", only.pos = TRUE,
    min.pct = 0.15, logfc.threshold = 0.2, min.cells.group = 20,
    max.cells.per.ident = 300, random.seed = 42
  )
}
if (nrow(markers) > 0L) {
  markers <- cbind(
    gene_id = markers$gene, gene_symbol = unname(symbols[markers$gene]),
    markers[, setdiff(names(markers), "gene"), drop = FALSE]
  )
} else {
  message("No cluster markers passed the filters.")
  markers <- data.frame(
    gene_id = character(), gene_symbol = character(), p_val = numeric(),
    avg_log2FC = numeric(), pct.1 = numeric(), pct.2 = numeric(),
    p_val_adj = numeric(), cluster = character()
  )
}
write.csv(markers, file.path(out_dir, "03_cluster_markers.csv"), row.names = FALSE)

# Each condition has one biological sample. This contrast summarizes expression
# across the two sections as counts, CPM and log2 fold change with a 1 CPM pseudocount.
counts <- AggregateExpression(
  joint, assays = "RNA", group.by = "condition", return.seurat = FALSE,
  verbose = FALSE
)$RNA
groups <- c("tACS", "sham")
if (!setequal(colnames(counts), groups)) stop("Expected tACS and sham in the joint object.")
counts <- counts[, groups, drop = FALSE]
library_sizes <- Matrix::colSums(counts)
if (any(library_sizes <= 0)) stop("Both samples must have positive total counts.")

cpm <- sweep(as.matrix(counts), 2L, library_sizes, "/") * 1e6
contrast <- data.frame(
  gene_id = rownames(counts),
  gene_symbol = unname(symbols[rownames(counts)]),
  tacs_count = as.numeric(counts[, "tACS"]),
  sham_count = as.numeric(counts[, "sham"]),
  tacs_cpm = cpm[, "tACS"],
  sham_cpm = cpm[, "sham"],
  log2_fc_tacs_vs_sham = log2((cpm[, "tACS"] + 1) / (cpm[, "sham"] + 1)),
  row.names = NULL
)
contrast <- contrast[order(abs(contrast$log2_fc_tacs_vs_sham), decreasing = TRUE), ]
write.csv(contrast, file.path(out_dir, "03_sample_expression_contrast.csv"), row.names = FALSE)
