# Chain pca -> knn -> cluster on the fixture and check the stage contracts.
# Run: pixi run test
suppressPackageStartupMessages({ library(Matrix); library(hdf5r); library(data.table) })

H5 <- normalizePath("tests/data/datasets_normalized_selected.h5")
K <- 10L; NN <- 15L
out <- tempfile("bixverse"); dir.create(out)

run <- function(script, dir, ...) {
  status <- system2("Rscript", c(script, "--output_dir", dir, "--name", "t", ...),
                    stdout = FALSE)
  stopifnot(status == 0)
}
table_of <- function(path) { d <- fread(path, sep = "\t"); list(ids = d[[1]], m = as.matrix(d[, -1])) }
# column-wise |correlation| of two score matrices, sign-free
agree <- function(a, b) abs(diag(cor(a, b)))

h5 <- H5File$new(H5, "r"); g <- h5[["matrix"]]
X <- t(as.matrix(sparseMatrix(i = g[["indices"]][], p = g[["indptr"]][], x = as.numeric(g[["data"]][]),
                              dims = g[["shape"]][], index1 = FALSE)))   # cells x genes
barcodes <- g[["barcodes"]][]; genes <- g[["genes"]][]; h5$close_all()

# PCA: scores and loadings match an exact standardised SVD on the leading PCs
run("pca.R", out, "--normalized_selected_h5", H5, "--n_components", K, "--random_seed", 42)
E <- table_of(file.path(out, "t_embedding.tsv")); V <- table_of(file.path(out, "t_loadings.tsv"))
stopifnot(identical(E$ids, barcodes), identical(V$ids, genes), dim(E$m) == c(nrow(X), K))
ref <- prcomp(X, scale. = TRUE, rank. = K)
stopifnot(agree(E$m, ref$x)[1:5] > 0.99, agree(V$m, ref$rotation)[1:5] > 0.99)

# --scale false: centred only
run("pca.R", file.path(out, "c"), "--normalized_selected_h5", H5, "--n_components", K,
    "--random_seed", 42, "--scale", "false")
Ec <- table_of(file.path(out, "c", "t_embedding.tsv"))$m
stopifnot(agree(Ec, prcomp(X, rank. = K)$x)[1:5] > 0.99)

# kNN: n_neighbors - 1 Euclidean neighbours per cell, exact, symmetric SNN
run("knn.R", out, "--embedding_tsv", file.path(out, "t_embedding.tsv"),
    "--n_neighbors", NN, "--random_seed", 42)
h5 <- H5File$new(file.path(out, "t_neighbors.h5"), "r")
cells <- h5[["cell_ids"]][]; n <- length(cells)
D <- t(sparseMatrix(i = h5[["indices"]][], p = h5[["indptr"]][], x = h5[["data"]][], dims = c(n, n), index1 = FALSE))
C <- sparseMatrix(i = h5[["connectivities/indices"]][], p = h5[["connectivities/indptr"]][],
                  x = h5[["connectivities/data"]][], dims = c(n, n), index1 = FALSE)
h5$close_all()
stopifnot(identical(cells, barcodes))
D <- as(D, "RsparseMatrix")
stopifnot(all(diff(D@p) == NN - 1), sum(diag(D)) == 0)
exact <- as.matrix(dist(E$m))
for (i in 1:200) {
  nb <- D@j[(D@p[i] + 1):D@p[i + 1]] + 1
  stopifnot(setequal(nb, order(exact[i, ])[2:NN]),                       # exact search
            isTRUE(all.equal(sort(D@x[(D@p[i] + 1):D@p[i + 1]]), unname(sort(exact[i, nb])), tolerance = 1e-4)))
}
stopifnot(isSymmetric(C), min(C@x) > 0, max(C@x) <= 1)

# Leiden: every cell labelled, same seed = same partition, resolution moves k
clusters <- function(tag, res) {
  run("cluster.R", file.path(out, tag), "--neighbors_h5", file.path(out, "t_neighbors.h5"),
      "--resolution", res, "--random_seed", 42)
  d <- fread(file.path(out, tag, "t_clusters.tsv"), sep = "\t")
  stopifnot(identical(names(d), c("cell_id", "cluster")), identical(d$cell_id, barcodes), !anyNA(d$cluster))
  d$cluster
}
a <- clusters("a", 1.0); b <- clusters("b", 1.0)
stopifnot(identical(a, b), 1 < length(unique(clusters("c", 0.2))), length(unique(clusters("c", 0.2))) < length(unique(a)))

# cluster-with-oracle: a count some resolution produces is hit exactly, from either side of 1
for (r in c(0.2, 3)) {
  k <- length(unique(clusters("r", r)))
  n_file <- file.path(out, "truth_num.txt"); writeLines(as.character(k), n_file)
  run("cluster_with_oracle.R", file.path(out, "o"), "--neighbors_h5", file.path(out, "t_neighbors.h5"),
      "--rawdata_clusters_truth_num", n_file, "--random_seed", 42)
  d <- fread(file.path(out, "o", "t_clusters.tsv"), sep = "\t")
  stopifnot(identical(d$cell_id, barcodes), length(unique(d$cluster)) == k)
}

# the search itself: same probes and choice as resolution_search.py on the shared cases
source("src/resolution_search.R")
for (cs in jsonlite::fromJSON("tests/resolution_search_cases.json", simplifyVector = FALSE)) {
  br <- do.call(rbind, lapply(cs$breaks, unlist))
  rs <- numeric(0)
  at <- function(r) { rs <<- c(rs, r); seq_len(br[max(which(br[, 1] <= r)), 2]) }
  got <- search_resolution(at, cs$n, log = function(m) NULL)
  e <- cs$expect
  if (!identical(rs, unlist(e$probes)) || got$k != e$k || got$resolution != e$resolution)
    stop("resolution_search case '", cs$name, "' differs from the Python twin")
}

unlink(out, recursive = TRUE)
cat("OK\n")
