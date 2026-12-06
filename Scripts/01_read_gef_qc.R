# From the project directory: Rscript Scripts/01_read_gef_qc.R [GEF_DIR] [OUTPUT_DIR]
# Requires Seurat v5, Matrix and hdf5r.
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(hdf5r)
})
options(Seurat.object.assay.version = "v5")

args <- commandArgs(trailingOnly = TRUE)
gef_dir <- if (length(args) >= 1L) args[[1L]] else "C6_E2_Adjusted"
out_dir <- if (length(args) >= 2L) args[[2L]] else "Scripts/output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

samples <- c(A06164C6 = "tACS", A06164E2 = "sham")
min_umi <- 200
max_mito_percent <- 5
min_cell_area <- 20

read_cellbin <- function(path, sample_id, condition) {
  h5 <- H5File$new(path, mode = "r")
  on.exit(h5$close_all())

  cells <- h5[["cellBin/cell"]][]
  genes <- h5[["cellBin/gene"]][]
  expression <- h5[["cellBin/cellExp"]][]

  gene_ids <- trimws(as.character(genes$geneID))
  gene_symbols <- trimws(as.character(genes$geneName))
  cell_ids <- paste(sample_id, cells$id, sep = "_")
  offsets <- c(as.integer(cells$offset), length(expression$geneID))
  if (anyNA(gene_ids) || any(!nzchar(gene_ids)) || anyDuplicated(gene_ids)) {
    stop("Expected unique, non-empty gene IDs in ", path)
  }
  if (anyNA(offsets) || offsets[1L] != 0L || any(diff(offsets) < 0L)) {
    stop("Invalid cell expression offsets in ", path)
  }

  # GEF gene indices and cell offsets are zero-based.
  counts <- sparseMatrix(
    i = as.integer(expression$geneID),
    p = offsets,
    x = as.numeric(expression$count),
    dims = c(length(gene_ids), length(cell_ids)),
    dimnames = list(gene_ids, cell_ids),
    index1 = FALSE
  )
  rm(expression)

  mito <- grepl("^mt-", gene_symbols, ignore.case = TRUE)
  if (!any(mito)) stop("No mitochondrial gene symbols found in ", path)
  n_umi <- Matrix::colSums(counts)
  percent_mt <- 100 * Matrix::colSums(counts[mito, , drop = FALSE]) / pmax(n_umi, 1)
  keep <- n_umi >= min_umi & percent_mt <= max_mito_percent & cells$area >= min_cell_area
  if (!any(keep)) stop("No cells passed QC for ", sample_id)

  meta <- data.frame(
    row.names = cell_ids[keep],
    sample_id = sample_id,
    condition = condition,
    x = as.numeric(cells$x[keep]),
    y = as.numeric(cells$y[keep]),
    area = as.numeric(cells$area[keep]),
    percent.mt = unname(percent_mt[keep])
  )
  object <- CreateSeuratObject(
    counts = counts[, keep, drop = FALSE], meta.data = meta,
    project = sample_id, min.cells = 0, min.features = 0
  )
  list(
    object = object,
    annotation = data.frame(gene_id = gene_ids, gene_symbol = gene_symbols),
    qc = data.frame(
      sample_id = sample_id, condition = condition,
      input_cells = length(cell_ids), retained_cells = ncol(object),
      median_umi = median(object$nCount_RNA), median_genes = median(object$nFeature_RNA),
      median_percent_mt = median(object$percent.mt)
    )
  )
}

qc <- annotation <- list()
for (sample_id in names(samples)) {
  path <- file.path(gef_dir, paste0(sample_id, ".adjusted.cellbin.gef"))
  message("Reading ", path)
  sample <- read_cellbin(path, sample_id, samples[[sample_id]])
  saveRDS(sample$object, file.path(out_dir, paste0("01_", sample_id, "_qc.rds")))
  qc[[sample_id]] <- sample$qc
  annotation[[sample_id]] <- sample$annotation
  rm(sample)
  invisible(gc())
}

genes <- unique(do.call(rbind, annotation))
if (anyDuplicated(genes$gene_id)) stop("Gene symbols disagree across files for the same gene ID.")
write.csv(genes, file.path(out_dir, "01_gene_annotation.csv"), row.names = FALSE)
write.csv(do.call(rbind, qc), file.path(out_dir, "01_qc_summary.csv"), row.names = FALSE)
