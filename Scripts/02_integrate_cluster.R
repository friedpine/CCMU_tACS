# From the project directory: Rscript Scripts/02_integrate_cluster.R [OUTPUT_DIR]
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1L) args[[1L]] else "Scripts/output"
c6 <- readRDS(file.path(out_dir, "01_A06164C6_qc.rds"))
e2 <- readRDS(file.path(out_dir, "01_A06164E2_qc.rds"))

# Pool the QC-filtered cells while retaining sample and condition labels.
joint <- merge(c6, y = e2, project = "C6_E2", merge.data = FALSE)
rm(c6, e2)
invisible(gc())

message("Running joint clustering on ", ncol(joint), " cells.")
set.seed(42)
pcs <- 1:30
joint <- NormalizeData(joint, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
joint <- FindVariableFeatures(joint, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
features <- VariableFeatures(joint)
joint <- ScaleData(joint, features = features, verbose = FALSE)
joint <- RunPCA(joint, features = features, npcs = length(pcs), verbose = FALSE)
joint <- FindNeighbors(joint, reduction = "pca", dims = pcs, k.param = 25, verbose = FALSE)
joint <- FindClusters(joint, algorithm = 4, resolution = 0.8, random.seed = 1, verbose = FALSE)
joint <- RunUMAP(joint, reduction = "pca", dims = pcs, umap.method = "uwot", seed.use = 42, verbose = FALSE)

umap <- DimPlot(joint, reduction = "umap", group.by = c("seurat_clusters", "condition"))
ggsave(file.path(out_dir, "02_umap.png"), umap, width = 10, height = 5, dpi = 200)

cluster_counts <- as.data.frame(table(joint$sample_id, joint$seurat_clusters))
names(cluster_counts) <- c("sample_id", "cluster", "cells")
write.csv(cluster_counts, file.path(out_dir, "02_cluster_counts.csv"), row.names = FALSE)

# Save counts, normalized expression and embeddings for downstream analysis.
joint[["RNA"]]$scale.data <- NULL
saveRDS(joint, file.path(out_dir, "02_joint_clusters.rds"))
