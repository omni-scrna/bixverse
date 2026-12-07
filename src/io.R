# Shared by the entrypoints: threads, h5 and TSV I/O.

suppressPackageStartupMessages({
  library(Matrix)
  library(hdf5r)
  library(data.table)
})

# bixverse's Rust side runs on rayon's global pool, every core by default; take
# the job's share instead (snakemake exports OMP_NUM_THREADS). Rayon reads this
# when the pool starts, i.e. at the first bixverse call, so set it before.
if (!nzchar(Sys.getenv("RAYON_NUM_THREADS")))
  Sys.setenv(RAYON_NUM_THREADS = Sys.getenv("OMP_NUM_THREADS", "1"))

# TENx-layout h5 (genes x cells CSC) -> genes x cells dgCMatrix with dimnames.
read_tenx <- function(path) {
  h5 <- H5File$new(path, "r"); on.exit(h5$close_all())
  g <- h5[["matrix"]]
  sparseMatrix(i = g[["indices"]][], p = g[["indptr"]][], x = as.numeric(g[["data"]][]),
               dims = g[["shape"]][], index1 = FALSE,
               dimnames = list(g[["genes"]][], g[["barcodes"]][]))
}

# /cell_ids + a CSR group, scipy layout (0-based); n x n dgCMatrix of that CSR's
# transpose, i.e. as.matrix(m)[j, i] = row i, column j. Symmetric graphs don't care.
read_csr_t <- function(h5, group, n) {
  g <- if (group == "") h5 else h5[[group]]
  sparseMatrix(i = g[["indices"]][], p = g[["indptr"]][], x = as.numeric(g[["data"]][]),
               dims = c(n, n), index1 = FALSE)
}

write_csr <- function(g, indptr, indices, data) {
  g[["data"]] <- as.numeric(data)
  g[["indices"]] <- as.integer(indices)
  g[["indptr"]] <- as.integer(indptr)
}

# fixed-length ASCII, the dtype the Python arms write (np.array(..., dtype="S"))
write_ids <- function(h5, name, ids) {
  h5$create_dataset(name, ids, dtype = H5T_STRING$new(size = max(nchar(ids, "bytes"))))
}

# id column first, then the matrix columns (the sibling layout)
write_tsv <- function(path, m, ids, id_name) {
  dt <- data.table(ids, m); setnames(dt, c(id_name, colnames(m)))
  fwrite(dt, path, sep = "\t")
  cat(sprintf("  wrote: %s\n", path))
}

# neighbors_h5 -> list(cells, g): the weighted igraph of /connectivities, each
# undirected edge once (upper triangle), as leiden_clustering() wants.
# Not graph_from_adjacency_matrix(A, mode = "upper"): on a 27k-cell SNN graph
# (2.3M nnz) its NA check, upper.tri() on the dense n x n, peaks at ~11 GB and
# 32 s; this edge list takes ~0.5 GB and 1 s. Fixed upstream in igraph/rigraph#2627
# (main, not in 2.3.4): drop this workaround once the env has igraph >= 3.
read_leiden_graph <- function(path) {
  h5 <- H5File$new(path, "r"); on.exit(h5$close_all())
  cells <- h5[["cell_ids"]][]
  U <- Matrix::summary(Matrix::triu(read_csr_t(h5, "connectivities", length(cells)), 1))
  g <- igraph::make_graph(rbind(U$i, U$j), n = length(cells), directed = FALSE)
  igraph::E(g)$weight <- U$x
  list(cells = cells, g = g)
}
