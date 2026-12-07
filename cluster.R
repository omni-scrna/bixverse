#!/usr/bin/env Rscript
# CLUST stage, bixverse-backed: leiden_clustering(), the engine of
# find_clusters_sc() (modularity Leiden, bixverse defaults for beta and
# iterations; the result depends on the seed, not on the thread count).
#
# It runs on /connectivities of neighbors_h5 (symmetric weights), whichever NNG
# arm wrote it. Output clusters_tsv: cell_id<TAB>cluster (1 = largest).

script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "src/common/cli.R"))
SCHEMA_DIR <- file.path(script_dir, SCHEMA_DIR)   # cli.R's default is relative to the cwd
source(file.path(script_dir, "src/io.R"))
suppressPackageStartupMessages(library(bixverse))

p <- arg_parser("CLUST stage, bixverse Leiden")
p <- add_base_args(p)
p <- add_stage_args(p, "CLUST")
p <- add_argument(p, "--resolution", type = "numeric", help = "modularity resolution")
p <- add_argument(p, "--random_seed", type = "integer", help = "Leiden seed")
args <- parse_args_outputs(p)
cat("Full command:", commandArgs(TRUE), "\n")
dir.create(args$output_dir, showWarnings = FALSE, recursive = TRUE)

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
cat(sprintf("  %d clusters\n", length(unique(labels))))

out <- output_path(args, "clusters_tsv", "_clusters.tsv")
fwrite(data.table(cell_id = cells, cluster = labels), out, sep = "\t")
cat(sprintf("  wrote: %s\n", out))
