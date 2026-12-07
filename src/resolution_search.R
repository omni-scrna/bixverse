# Bisect the Leiden resolution toward a target cluster count (the
# cluster-with-oracle entrypoint).
#
# Twin of resolution_search.py (brisc, scanpy and rapids-singlecell modules):
# the same steps, so every oracle arm searches the same schedule. tests/resolution_search_cases.json
# pins the probe sequence both must reproduce; change the two together.
#
# From hi = 1, multiply hi by 4 until it reaches n clusters (stop past 1000),
# then bisect on log(resolution) between lo = 1e-3 and hi. The count rises with
# the resolution but not strictly (it can step past n, or dip), so every probe
# is scored and the closest one kept, ties to the lower resolution. Stops on an
# exact hit, when hi / lo < 1 + 1e-4, or after max_iter bisection probes. If n
# is out of reach (below the graph's component count, or past hi), the closest
# partition is returned.

# cluster_at(resolution) -> labels. Returns list(resolution, k, labels, probes).
search_resolution <- function(cluster_at, n, lo = 1e-3, hi = 1, max_iter = 40,
                              log = function(m) cat(m, "\n", sep = "")) {
  best <- list(k = Inf, resolution = Inf); probes <- 0L
  probe <- function(r) {
    probes <<- probes + 1L
    labels <- cluster_at(r)
    k <- length(unique(labels))
    log(sprintf("  resolution %.5g -> %d clusters", r, k))
    d <- abs(k - n); bd <- abs(best$k - n)
    if (d < bd || (d == bd && r < best$resolution))
      best <<- list(resolution = r, k = k, labels = labels)
    k
  }
  while (probe(hi) < n && hi < 1000) { lo <- hi; hi <- hi * 4 }
  for (i in seq_len(max_iter)) {
    if (best$k == n || hi / lo < 1 + 1e-4) break
    mid <- sqrt(lo * hi)
    if (probe(mid) < n) lo <- mid else hi <- mid
  }
  c(best, probes = probes)
}

