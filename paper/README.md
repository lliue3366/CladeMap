# RNA paper workflow

Start with the [organized notebook](neuro_adata_stavia_fig2_clademap_organized.ipynb). Sections 3–7 cover VIA, graph construction, root choice and shortest paths. Sections 8–11 explain grouping and boundaries. The [automated notebook](neuro_adata_stavia_automated.ipynb) reads existing caches.

| Task | Source |
| --- | --- |
| Reference integration | [Normalization, PCA, Harmony and UMAP](neuro_wt_adata_integrate_reg.py) |
| Full development history | [Original code cells](neuro_adata_stavia.ipynb) |
| Figure 2 | [Panels a–g](generate_final_fig2_clademap.py) and [45 degree rotation](generate_rotated_clademap.py) |
| Eight regions for tumor mapping | [Original cells 27–42](phgg_to_clademap.ipynb). Cell 33 removes selected nodes from G5 and G10, then merges G2 into G1 and G7 into G4. Cell 42 saves the coordinates. |
| Query mapping | [Reference HVG intersection and ingest](all_tumor_projection.ipynb) |
| Developmental scores | [Ten-neighbor transfer](all_projected_tumorcells_pseudotime.ipynb) |
| MB | [Malignant subset](build_mb_malignant_only_inputs.py) and [projection](plot_mb_malignant_only_clademap.py) |
| PHGG and PLGG | [Projection](f4a_phgg_plgg_clademap_hybrid_vector.py) |
| GGM | [Intermediate states](ggm_branch_identity_intermediate_annotation.ipynb), [reference comparison](define_reference_rg_ipc_intermediate.py) and [projection](f5a_ggm_clademap_hybrid_vector.py) |

These source files retain server paths, installation commands and output writes. Review paths before running. Outputs were removed from notebooks. Code-only exports preserve the original cell numbers in comments. [Source checksums](sources.tsv) refer to server originals. The [historical archive](archive) documents earlier steps and uses its original relative paths. Its figure settings do not supersede the later tumor mapping settings.

The initial merge requires objects loaded in an earlier session. Some upstream writers, the exact historical Python 3.10.9 environment, and the trained VIA object are unavailable in this repository. The figure scripts may require those external inputs.
