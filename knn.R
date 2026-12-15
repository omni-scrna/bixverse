#!/usr/bin/env Rscript
# NNG stage, bixverse-backed: generate_sc_knn() + the SNN graph, the two halves
# of bixverse's find_neighbours_sc() at params_sc_neighbours() defaults:
# kmknn search (exact), Euclidean, Jaccard SNN with pruning 1/16.
#
# Output neighbors_h5, the layout every CLUST arm and graph metric reads:
#   /cell_ids                               bytes (n_cells,)
#   /data /indices /indptr                  kNN Euclidean distances, CSR, at the root
#   /connectivities/{data,indices,indptr}   SNN Jaccard weights, CSR, symmetric
#
# n_neighbors counts the cell itself (scanpy's convention); bixverse's k does
# not, so k = n_neighbors - 1, the same row degree as nn_scanpy and nn_brisc.

suppressPackageStartupMessages({
  library(bixverse)
  library(obkit)
})
source("src/io.R")

args <- cli_schema("src/common/schema/NNG.json") |>
  cli_params(
    n_neighbors = "integer",   # neighbourhood size, the cell itself included
    random_seed = "integer"    # seed of the index build
  ) |>
  cli_outputs("neighbors_h5") |>
  cli_parse()

print_cmdline()
print_args(args)

df <- fread(args$embedding_tsv, sep = "\t")   # first column = cell ids
embd <- as.matrix(df[, -1])
rownames(embd) <- cells <- as.character(df[[1]])
n <- nrow(embd)

nn_params <- params_sc_neighbours(knn = list(k = args$n_neighbors - 1L))
knn <- generate_sc_knn(embd, nn_params, seed = args$random_seed, .verbose = FALSE)
idx <- get_knn_mat(knn)    # 0-based, nearest first, self excluded
dst <- get_knn_dist(knn)   # Euclidean, not squared
k <- ncol(idx)
stopifnot(k == args$n_neighbors - 1L, nrow(idx) == n)

snn <- rs_graph_to_csr(rs_sc_knn_graph(idx, NULL, nn_params, 0L))

out <- args$outputs[["neighbors_h5"]]
h5 <- H5File$new(out, "w")
write_ids(h5, "cell_ids", cells)
write_csr(h5, seq(0L, n * k, by = k), t(idx), t(dst))   # row-major flatten
write_csr(h5$create_group("connectivities"), snn$indptr, snn$indices, snn$data)
h5$close_all()
print_message(sprintf("wrote: %s (%d kNN edges, %d SNN edges)", out, n * k, length(snn$data)))
