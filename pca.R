#!/usr/bin/env Rscript
# PCA stage, bixverse-backed: rs_random_svd(), the randomised SVD behind
# bixverse's calculate_pca_sc(svd_solver = "randomised").
#
# calculate_pca_sc() itself reads raw counts from a bixverse store and
# log-normalises them; the NORM stage has already normalised this input, so the
# in-memory solver runs on it as is. --scale scales genes to unit variance
# (bixverse's default, params_sc_pca(normalise_variance = TRUE)); --scale False
# only centres, the estimand of the scanpy / scrapper arms.
#
# Outputs: embedding_tsv (cells x k, PC1..PCk, scores = U*S), loadings_tsv (genes x k).

suppressPackageStartupMessages({
  library(bixverse)
  library(obkit)
})
source("src/io.R")

args <- cli_schema("src/common/schema/PCA.json") |>
  cli_params(
    n_components = "integer",
    random_seed  = "integer",   # seed of the random projection
    scale        = "logical"    # unit-variance genes first
  ) |>
  cli_outputs("embedding_tsv", "loadings_tsv") |>
  cli_parse()

print_cmdline()
print_args(args)
logger_init(dir = dirname(args$outputs[["embedding_tsv"]]))   # obkit-events.jsonl next to the outputs

with_logger_phase("load", X <- read_tenx(args$normalized_selected_h5),
                  attrs = list(n_genes = nrow(X), n_cells = ncol(X)))
print_message(sprintf("matrix (genes x cells): %d x %d, threads: %s",
                      nrow(X), ncol(X), Sys.getenv("RAYON_NUM_THREADS")))

# ponytail: densifies cells x genes in float64 (n_cells * n_genes * 8 bytes,
# 1.6 GB at 100k cells x 2k genes); bixverse's sparse solver only reads its own store.
k <- args$n_components
with_logger_phase("pca", svd <- rs_random_svd(as.matrix(t(X)), args$scale, k, args$random_seed, NULL, NULL),
                  attrs = list(n_components = k, scale = args$scale))
E <- svd$scores[, 1:k, drop = FALSE]
V <- svd$v[, 1:k, drop = FALSE]
stopifnot(dim(E) == c(ncol(X), k), all(is.finite(E)), dim(V) == c(nrow(X), k))
colnames(E) <- colnames(V) <- paste0("PC", 1:k)
rownames(E) <- colnames(X)
rownames(V) <- rownames(X)

with_logger_phase("write", {
  write_embeddings(E, args$outputs[["embedding_tsv"]])
  write_loadings(V, args$outputs[["loadings_tsv"]])
})
