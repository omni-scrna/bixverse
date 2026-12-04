# test that all runtime dependencies load cleanly
for (p in c("bixverse", "hdf5r", "Matrix", "igraph", "data.table", "argparser", "jsonlite"))
  suppressPackageStartupMessages(library(p, character.only = TRUE))
cat("OK", as.character(packageVersion("bixverse")), "\n")
