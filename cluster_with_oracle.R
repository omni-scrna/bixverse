#!/usr/bin/env Rscript
# CLUST_O stage, bixverse Leiden told the number of clusters: searches the
# resolution that gives the count in --rawdata_clusters_truth_num (src/resolution_search.R, the same schedule
# as the other modules' cluster-with-oracle) and writes that partition, so arms
# compare at matched granularity. Otherwise as cluster.R.

script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "src/common/cli.R"))
SCHEMA_DIR <- file.path(script_dir, SCHEMA_DIR)   # cli.R's default is relative to the cwd
source(file.path(script_dir, "src/io.R"))
source(file.path(script_dir, "src/resolution_search.R"))
suppressPackageStartupMessages(library(bixverse))

p <- arg_parser("CLUST stage, bixverse Leiden at a given number of clusters")
p <- add_base_args(p)
p <- add_stage_args(p, "CLUST")
p <- add_argument(p, "--rawdata_clusters_truth_num", help = "file holding the true number of clusters")
p <- add_argument(p, "--random_seed", type = "integer", help = "Leiden seed")
args <- parse_args_outputs(p)
cat("Full command:", commandArgs(TRUE), "\n")
n <- as.integer(readLines(args$rawdata_clusters_truth_num, n = 1, warn = FALSE))
stopifnot(!is.na(n), n >= 1)
dir.create(args$output_dir, showWarnings = FALSE, recursive = TRUE)

G <- read_leiden_graph(args$neighbors_h5); cells <- G$cells
hit <- search_resolution(function(r) leiden_clustering(G$g, resolution = r, seed = args$random_seed),
                         n)
labels <- hit$labels
stopifnot(length(labels) == length(cells), !anyNA(labels))
cat(sprintf("  resolution %.5g gives %d clusters (target %d), %d Leiden runs\n",
            hit$resolution, hit$k, n, hit$probes))

out <- output_path(args, "clusters_tsv", "_clusters.tsv")
fwrite(data.table(cell_id = cells, cluster = labels), out, sep = "\t")
cat(sprintf("  wrote: %s\n", out))
