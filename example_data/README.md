# Data guide

The H5AD files contain X_umap in obsm plus celltype and either age_group or batch in obs. They preserve the server row order. Use these for plotting and stage transfer only.

- reference_example.h5ad derives from neuro_all_wt_adata_final.h5ad.
- query_example.h5ad derives from tumor_query_adata_hvg.h5ad.
- non84_shortest_path_df.csv and node_coordinates.csv hold graph paths and positions. The spelling of milestone_egdes_df.csv follows the source.
- groups.json contains the curated node IDs and coordinates before rotation. reference_stage_scores.csv lists the 12 ordinal age scores.
- paper/ holds original graph caches and compressed plotting tables. Decompress CSVs before use with legacy scripts. Keep raw UMAP and rotated display coordinates separate. Only load trusted pickle files.

The MB plotting table contains 25,181 malignant cells within regions. The glioma table contains 12,681 PHGG and 11,314 PLGG cells. GGM has 22,517 cells, including 5,481 candidate RG–IPC intermediate cells. The GGM distance cutoff applies to this dataset alone.

Cell-level files in paper/ retain original study identifiers. Check source data permissions before making this repository public.
