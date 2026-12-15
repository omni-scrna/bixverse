#!/usr/bin/env Rscript
# CLUST stage, bixverse-backed: leiden_clustering(), the engine of
# find_clusters_sc() (modularity Leiden, bixverse defaults for beta and
# iterations; the result depends on the seed, not on the thread count).
#
# It runs on /connectivities of neighbors_h5 (symmetric weights), whichever NNG
# arm wrote it. Output clusters_tsv: cell_id<TAB>cluster (1 = largest).

suppressPackageStartupMessages({
  library(bixverse)
  library(obkit)
})
source("src/io.R")

args <- cli_schema("src/common/schema/CLUST.json") |>
  cli_params(
    resolution  = "numeric",   # modularity resolution
    random_seed = "integer"    # Leiden seed
  ) |>
  cli_outputs("clusters_tsv") |>
  cli_parse()

print_cmdline()
print_args(args)

h5 <- H5File$new(args$neighbors_h5, "r")
cells <- h5[["cell_ids"]][]
A <- read_csr_t(h5, "connectivities", length(cells))
h5$close_all()

# each undirected edge once (upper triangle), as leiden_clustering() wants.
# Not graph_from_adjacency_matrix(A, mode = "upper"): on a 27k-cell SNN graph
# (2.3M nnz) its NA check, upper.tri() on the dense n x n, peaks at ~11 GB and
# 32 s; this edge list takes ~0.5 GB and 1 s. Fixed upstream in igraph/rigraph#2627
# (main, not in 2.3.4): drop this workaround once the env has igraph >= 3.
U <- Matrix::summary(Matrix::triu(A, 1))
g <- igraph::make_graph(rbind(U$i, U$j), n = length(cells), directed = FALSE)
igraph::E(g)$weight <- U$x
labels <- leiden_clustering(g, resolution = args$resolution, seed = args$random_seed)
stopifnot(length(labels) == length(cells), !anyNA(labels))
print_message(sprintf("%d clusters", length(unique(labels))))

out <- args$outputs[["clusters_tsv"]]
fwrite(data.table(cell_id = cells, cluster = labels), out, sep = "\t")
print_message(sprintf("wrote: %s", out))
