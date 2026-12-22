suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(anndataR)
})

SCE_PATH <- "/projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS"
OUT_H5AD <- "/projects/shared/intronic_bam/datasets/BE1/BE1_subset_100x100.h5ad"
N_CELLS  <- 100
N_GENES  <- 100
set.seed(42)

sce <- readRDS(SCE_PATH)
sce <- sce[, !is.na(sce$low_qc)]

## 100 cellule casuali, stratificate per low_qc (mantiene la proporzione)
idx_low  <- which(sce$low_qc)
idx_pass <- which(!sce$low_qc)
n_low    <- max(1, round(N_CELLS * length(idx_low) / ncol(sce)))
cells    <- sort(c(sample(idx_low, n_low), sample(idx_pass, N_CELLS - n_low)))
sce_sub  <- sce[, cells]

## 100 geni: i più espressi nelle cellule scelte (evita righe tutte zero)
genes   <- order(Matrix::rowSums(counts(sce_sub)), decreasing = TRUE)[seq_len(N_GENES)]
sce_sub <- sce_sub[genes, ]

## Tieni solo counts come assay ed elimina ciò che spesso blocca la conversione
assays(sce_sub)  <- list(counts = counts(sce_sub))
altExps(sce_sub) <- list()
metadata(sce_sub) <- list()
reducedDims(sce_sub) <- reducedDims(sce_sub)[c("scGPT", "GeneFormer")]
## Embedding: restano tutte le dimensioni, solo le 100 cellule (finiscono in obsm)
print(reducedDimNames(sce_sub))   # es. "scGPT", "GeneFormer"
print(sapply(reducedDims(sce_sub), dim))

write_h5ad(sce_sub, OUT_H5AD, mode = "w")
