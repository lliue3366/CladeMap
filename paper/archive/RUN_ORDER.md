# Final CladeMap construction: step by step

This is the final-source route for the RNA CladeMap shown in the target image.  Paths are original source paths.  Snapshot copies with identical contents are available in `source_snapshots/`.

## 00. Merge reference cohorts

Source: [merge_data.py](/home4/lx/pbt_emb_ori_resluts/clademap_workflow/source_snapshots/merge_data.py)

The script harmonises gene names, takes intersecting genes, concatenates Jiao, Herring, Sepp and Zhou reference cohorts, standardises stage/region metadata, and writes:

`/home4/lx/all_wt_data/childhood_data/all_wt_adata_merged.h5ad`

It also creates an integrated inspection object.  The raw Herring 10x `.h5` input files are present in `childhood_data/postnatal_cortex_data_Herring/filtered_snRNA/`; the script itself assumes the Herring/Sepp/Zhou AnnData objects have already been created.  See `notes/REPRODUCIBILITY_GAPS.md` before treating this as a standalone raw-data runner.

## 01. Atlas annotation and neural-cell selection

Source: [all_wt_adata_atlas_annotation.ipynb](/home4/lx/pbt_emb_ori_resluts/clademap_workflow/source_snapshots/all_wt_adata_atlas_annotation.ipynb)

This notebook explores the merged atlas, assigns cell types from Leiden/marker evidence, removes non-neural populations and writes the neural reference object:

`/home4/lx/all_wt_data/childhood_data/neuro_all_wt_adata_1.h5ad`

It contains more than one exploratory integration branch.  The final neural object is the one consumed by step 02; only that route belongs to this package’s final path.

## 02. Final reference integration

Source: [neuro_wt_adata_integrate_reg.py](/home4/lx/pbt_emb_ori_resluts/clademap_workflow/source_snapshots/neuro_wt_adata_integrate_reg.py)

Exact original operations:

1. restores `raw_counts` into `X`;
2. calculates QC metrics;
3. normalises to 10,000 and log-transforms;
4. selects 2,000 dataset-aware HVGs;
5. regresses `total_counts`, scales, PCA and Harmony-integrates by `dataset`;
6. builds neighbours from `X_pca_harmony` and computes UMAP.

Output:

`/home4/lx/all_wt_data/childhood_data/neuro_all_wt_adata_1_integrated_1.h5ad`

## 03. Final cell-type renaming

Source: [neuro_adata_reannotation.ipynb](/home4/lx/pbt_emb_ori_resluts/clademap_workflow/source_snapshots/neuro_adata_reannotation.ipynb)

The final change is `OPC → ODC1` and `oligodendrocyte → ODC2`.  The notebook writes the logical final reference object named `neuro_all_wt_adata_final.h5ad`.

The original output path no longer exists, while the current final reference exists at:

`/home4/lx/all_wt_data/childhood_data/final_merged_rna_adata/neuro_all_wt_adata_final.h5ad`

This existing file has 481,836 cells, 17,624 genes and `X_pca`, `X_pca_harmony`, `X_umap`.  The path mismatch is recorded rather than corrected in the original code.

## 04. Build the final CladeMap

Source: [neuro_adata_stavia.ipynb](/home4/lx/pbt_emb_ori_resluts/clademap_workflow/source_snapshots/neuro_adata_stavia.ipynb)

This is the definitive source for the target tree.  Important source cell indices are zero-based notebook JSON cell indices.

| Original cells | Original operation | Result used downstream |
|---|---|---|
| 2, 6–11 | load final reference; encode developmental stages; run VIA on first 30 `X_pca` components; construct 150-milestone bundle | `v0`, milestone embedding and bundle |
| 15–36 | convert bundled paths to graph nodes and map milestones to graph nodes | `update_nodeid_to_coords`, milestone-node correspondence |
| 45–51 | assign dominant milestone cell type; select original root node 84; Dijkstra root paths | `all_paths` |
| 58–65 | calculate path Jaccard similarity and form ten clusters | `non84_milestone_cluster_1_dict` |
| 80–98 | identify shared edges and clade roots; apply the original manual group pruning | final `group_coords` |
| 101–105 | form alpha shapes and plot cell-type-labelled clades | target visual route |
| 117–118 | save/load the cache used by downstream plots | `mapping_plot_data/` |

The target clade rendering uses the original colours and parameters: `alpha = 0.28`; G1 red, G3 blue, G5 purple, G6 brown, G8 cyan, G9 yellow and G10 magenta.  The original graph root is milestone 84; it must not be confused with root 15 from the separate RNA/ATAC-integrated CladeMap branch.

## 05. Outputs retained from the original run

- `/home4/lx/all_wt_data/stavia/v0.joblib`
- `/home4/lx/all_wt_data/stavia/mapping_plot_data/update_nodeid_to_coords.pkl`
- `/home4/lx/all_wt_data/stavia/mapping_plot_data/milestones_150.pkl`
- `/home4/lx/all_wt_data/stavia/mapping_plot_data/milestone_coords.pkl`
- `/home4/lx/all_wt_data/stavia/mapping_plot_data/non84_milestone_cluster_1_dict.pkl`
- `/home4/lx/all_wt_data/stavia/mapping_plot_data/milestone_to_celltype.pkl`
- `/home4/lx/all_wt_data/stavia/mapping_plot_data/group_data.pkl`
- `/home4/lx/all_wt_data/stavia/mapping_plot_data/all_paths.pkl`
- `/home4/lx/all_wt_data/stavia/mapping_plot_data/group_color_map.json`

These objects are the practical reproducibility boundary for the final tree.  They allow inspection and the original plotting code to be understood without rerunning the 92 GB reference data analysis.
