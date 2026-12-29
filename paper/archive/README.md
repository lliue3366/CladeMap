# Original CladeMap workflow package

This package documents the source-locked workflow for the final CladeMap shown by the user: the original RNA-reference tree with coloured clades and cell-type labels.  It deliberately uses the original code rather than a rewritten implementation.

## What this package contains

- `source_snapshots/`: byte-for-byte, read-only copies of the five source files selected for the final route.  Their SHA-256 values are recorded in `manifests/SOURCE_LOCK.tsv`.
- `manifests/`: source paths, data paths, expected outputs and exact notebook-cell locations.
- `RUN_ORDER.md`: a readable explanation of the construction sequence.
- `notes/`: target-figure identification and reproducibility limitations discovered from the original code.

No H5AD is copied here: the reference objects are 13–92 GB.  Their original absolute paths are recorded instead, so the workflow remains traceable without duplicating data.

## Target figure and selected final route

The target is the **original RNA-only CladeMap**, not the later RNA/ATAC-integrated `new_clademap_0.ipynb` branch.

The target’s cell-type labels and G1/G3/G5/G6/G8/G9/G10 legend correspond to the cell-type-labelled clade rendering in `neuro_adata_stavia.ipynb`, especially cell 105.  The same notebook creates the VIA object, the 150 milestones, root-to-terminal shortest paths, Jaccard clusters, clade roots, alpha shapes and saved cache files.

```text
raw cohort objects
  └─ merge_data.py
       └─ all_wt_adata_merged.h5ad
            └─ all_wt_adata_atlas_annotation.ipynb
                 └─ neuro_all_wt_adata_1.h5ad
                      └─ neuro_wt_adata_integrate_reg.py
                           └─ neuro_all_wt_adata_1_integrated_1.h5ad
                                └─ neuro_adata_reannotation.ipynb
                                     └─ final reference RNA AnnData
                                          └─ neuro_adata_stavia.ipynb
                                               ├─ v0.joblib
                                               ├─ mapping_plot_data/
                                               └─ final cell-type-labelled CladeMap
```

The first merge script relies on pre-existing `jiao_adata`, `herring_adata`, `sepp_adata` and `zhou_adata` objects; the original source file does not instantiate all of them.  That limitation is intentionally retained and documented rather than silently repaired.

## Source-lock policy

The original files under `/home4/lx/all_wt_data` have not been modified.  Source snapshots in this package were copied without path substitution, parameter editing, cell removal or reformatting, then made read-only.  Do not edit a snapshot in place; its checksum must remain identical to the source listed in `SOURCE_LOCK.tsv`.

## Important: this is not yet an isolated one-click rerun

The selected original scripts write to their hard-coded original paths.  Running them directly would overwrite or create files under the original data tree, which violates the requested no-touch rule.  Therefore this package intentionally does **not** include a wrapper that runs them.

To turn it into a runnable isolated workflow later, a separate output-redirection layer must be explicitly approved.  Such a layer can preserve every original file unchanged, but it must be added as new code and its behaviour checked against the locked source snapshots.

Start with [RUN_ORDER.md](RUN_ORDER.md), then inspect the source snapshots in numeric order.
