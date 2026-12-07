# bixverse

[bixverse](https://github.com/GregorLueg/bixverse) 0.10.0 arms (R, Rust backend; conda
package `r-bixverse` from the almost-conductor channel) for the omni-scrna split-stages
plan, api 0.8.

| entrypoint | stage | upstream call | parameters |
| --- | --- | --- | --- |
| `pca` | PCA | `rs_random_svd()` | `n_components`, `random_seed`, `scale` (default true) |
| `knn` | NNG | `generate_sc_knn()` + `rs_sc_knn_graph()` | `n_neighbors`, `random_seed` |
| `cluster` | CLUST | `leiden_clustering()` | `resolution`, `random_seed` |
| `cluster-with-oracle` | CLUST_O | `leiden_clustering()` at the resolution giving the true number of clusters (`--rawdata_clusters_truth_num`; `src/resolution_search.R`) | `random_seed` |

Everything not listed is left at the bixverse default.

bixverse's `SingleCells` pipeline (`calculate_pca_sc` → `find_neighbours_sc` →
`find_clusters_sc`) reads raw counts from its own on-disk store and normalises them
itself. The stage inputs here are already normalised, so the entrypoints call the
in-memory functions those methods are built on, with the same defaults.

What differs from the sibling arms:

- **PCA is standardised by default** (`params_sc_pca(normalise_variance = TRUE)`);
  `scale: "false"` only centres, as scanpy, scrapper and rapids do. It is a
  randomised SVD (10 oversamples, 2 power iterations), on a **dense** copy of the
  matrix: n_cells × n_genes × 8 bytes.
- **kNN is exact** (kmknn, the bixverse default). `n_neighbors` counts the cell
  itself, as in scanpy, so bixverse is asked for `k = n_neighbors - 1`.
- **`/connectivities` is the Jaccard SNN graph** (edges under 1/16 pruned), not scanpy's
  UMAP weights.
- **Leiden optimises modularity** and depends on the seed only, not on threads.
  Cluster 1 is the largest.
- Threads come from `OMP_NUM_THREADS` (default 1), passed on as `RAYON_NUM_THREADS`.

```
pixi run test         # pca -> knn -> cluster on tests/data, checks the contracts
pixi run export-env   # regenerate envs/bixverse.yml
```
