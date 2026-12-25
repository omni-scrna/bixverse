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
  print_message(sprintf("wrote: %s", path))
}

# What one stage passes to the next, under the names the sibling modules use. A driver that runs
# the stages in one R process (sc-brrr's fuser) swaps these for an in-memory handoff, so a stage
# must read and write these artifacts only through them. Writers take (object, path).

# embedding: cells x k matrix, cell ids as rownames, PC1..PCk as colnames
write_embeddings <- function(E, path) write_tsv(path, E, rownames(E), "cell_id")
read_embeddings <- function(path) {
  df <- fread(path, sep = "\t")   # first column = cell ids
  E <- as.matrix(df[, -1])
  rownames(E) <- as.character(df[[1]])
  E
}

write_loadings <- function(V, path) write_tsv(path, V, rownames(V), "gene_id")

# graph: list(cells, idx, dst, snn): cells x k neighbour indices (0-based, nearest first) and
# Euclidean distances, and the SNN graph as list(indptr, indices, data), CSR, 0-based.
write_graph <- function(g, path) {
  n <- nrow(g$idx); k <- ncol(g$idx)
  h5 <- H5File$new(path, "w"); on.exit(h5$close_all())
  write_ids(h5, "cell_ids", g$cells)
  write_csr(h5, seq(0L, n * k, by = k), t(g$idx), t(g$dst))   # row-major flatten
  write_csr(h5$create_group("connectivities"), g$snn$indptr, g$snn$indices, g$snn$data)
  print_message(sprintf("wrote: %s (%d kNN edges, %d SNN edges)", path, n * k, length(g$snn$data)))
}
# cells and snn only: clustering reads nothing else, and other arms' kNN rows may differ in length
read_graph <- function(path) {
  h5 <- H5File$new(path, "r"); on.exit(h5$close_all())
  g <- h5[["connectivities"]]
  list(cells = h5[["cell_ids"]][],
       snn = list(indptr = g[["indptr"]][], indices = g[["indices"]][], data = as.numeric(g[["data"]][])))
}

# labels: data.table(cell_id, cluster)
write_labels <- function(labels, path) {
  fwrite(labels, path, sep = "\t")
  print_message(sprintf("wrote: %s", path))
}
