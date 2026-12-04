#!/usr/bin/env Rscript
# PCA stage, bixverse-backed: rs_random_svd(), the randomised SVD behind
# bixverse's calculate_pca_sc(svd_solver = "randomised").
#
# calculate_pca_sc() itself reads raw counts from a bixverse store and
# log-normalises them; the NORM stage has already normalised this input, so the
# in-memory solver runs on it as is. Genes are scaled to unit variance by
# default (params_sc_pca(normalise_variance = TRUE), the bixverse default);
# --scale false only centres, the estimand of the scanpy / scrapper arms.
#
# Outputs: embedding_tsv (cells x k, PC1..PCk, scores = U*S), loadings_tsv (genes x k).

script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "src/common/cli.R"))
SCHEMA_DIR <- file.path(script_dir, SCHEMA_DIR)   # cli.R's default is relative to the cwd
source(file.path(script_dir, "src/io.R"))
suppressPackageStartupMessages(library(bixverse))

p <- arg_parser("PCA stage, bixverse randomised SVD")
p <- add_base_args(p)
p <- add_stage_args(p, "PCA")
p <- add_argument(p, "--n_components", type = "integer", help = "number of PCs")
p <- add_argument(p, "--random_seed", type = "integer", help = "seed of the random projection")
p <- add_argument(p, "--scale", default = "true", help = "true|false: unit-variance genes first")
args <- parse_args_outputs(p)
stopifnot(args$scale %in% c("true", "false"))
cat("Full command:", commandArgs(TRUE), "\n")
dir.create(args$output_dir, showWarnings = FALSE, recursive = TRUE)

X <- read_tenx(args$normalized_selected_h5)
cat(sprintf("  matrix (genes x cells): %d x %d, threads: %s\n",
            nrow(X), ncol(X), Sys.getenv("RAYON_NUM_THREADS")))

# ponytail: densifies cells x genes in float64 (n_cells * n_genes * 8 bytes,
# 1.6 GB at 100k cells x 2k genes); bixverse's sparse solver only reads its own store.
k <- args$n_components
svd <- rs_random_svd(as.matrix(t(X)), args$scale == "true", k, args$random_seed, NULL, NULL)
E <- svd$scores[, 1:k, drop = FALSE]
V <- svd$v[, 1:k, drop = FALSE]
stopifnot(dim(E) == c(ncol(X), k), all(is.finite(E)), dim(V) == c(nrow(X), k))
colnames(E) <- colnames(V) <- paste0("PC", 1:k)

write_tsv(output_path(args, "embedding_tsv", "_embedding.tsv"), E, colnames(X), "cell_id")
write_tsv(output_path(args, "loadings_tsv", "_loadings.tsv"), V, rownames(X), "gene_id")
