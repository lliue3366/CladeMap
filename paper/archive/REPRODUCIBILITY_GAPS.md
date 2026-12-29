# Source-locked reproducibility gaps

These are facts found in the original source; they are not repaired in this workflow package.

1. `merge_data.py` begins after some input objects have already been loaded.  It declares `adata_list` but does not create the `month_*`, `herring_adata`, `sepp_adata` or `zhou_adata` objects in the file.  The Herring raw 10x H5 files are present, and the Jiao H5AD path is explicit; the exact source-loading code for Sepp and Zhou is not part of this final script.
2. The atlas annotation notebook has exploratory branches.  It starts from `all_wt_adata_merged.h5ad`, but later reloads `neuro_all_wt_adata.h5ad` before writing `neuro_all_wt_adata_1.h5ad`.  No writer for that historical intermediate was found in the searched source tree.
3. The original reannotation and CladeMap notebook refer to `/home4/lx/all_wt_data/childhood_data/neuro_all_wt_adata_final.h5ad`.  That path is absent.  A same-named final file currently exists under `childhood_data/final_merged_rna_adata/` and has the expected 481,836 × 17,624 shape and embeddings, but this package does not patch the source path.
4. Original code uses hard-coded output locations under `/home4/lx/all_wt_data`.  Running a copied snapshot therefore could modify the original data tree.  The package is deliberately source-locked and non-executing until an explicitly approved, separately tested output-redirection layer is added.
5. Cells 97–98 of `neuro_adata_stavia.ipynb` manually prune and merge selected clade groups.  This is part of the original final route and is retained exactly in the locked notebook rather than replaced by a new rule.
