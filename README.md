# Stereo-seq cell-bin analysis

This R workflow processes two adjusted Stereo-seq cell-bin GEF files from mouse brain sections. It covers cell quality control, joint clustering, cluster marker analysis, and a descriptive comparison of sample-level expression.

## Inputs

Place the two files in `C6_E2_Adjusted/` at the repository root.

| File | Condition |
| --- | --- |
| `A06164C6.adjusted.cellbin.gef` | Active 40 Hz tACS |
| `A06164E2.adjusted.cellbin.gef` | Sham |

## Run the workflow

The scripts use R with Seurat 5, Matrix, hdf5r, ggplot2, and leidenbase. Run them in order from the repository root.

```sh
Rscript Scripts/01_read_gef_qc.R
Rscript Scripts/02_integrate_cluster.R
Rscript Scripts/03_differential_expression.R
```

| Script | What it does |
| --- | --- |
| `01_read_gef_qc.R` | Reads counts and spatial coordinates, matches features by gene ID, and retains cells with at least 200 UMIs, at most 5% mitochondrial counts, and a segmented area of at least 20 in GEF coordinate units. |
| `02_integrate_cluster.R` | Merges the samples, normalizes expression, and runs PCA, Leiden clustering, and UMAP. |
| `03_differential_expression.R` | Identifies cluster markers and summarizes tACS versus sham using aggregated counts, counts per million, and log₂ fold changes. |

Outputs are written to `Scripts/output/`. There is one biological sample per condition, so the tACS versus sham comparison is descriptive.
