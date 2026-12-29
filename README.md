# CladeMap

CladeMap maps query cells onto a developmental reference tree. It uses shared paths to define lineage regions and retains the connections between regions to study candidate intermediate states.

![Four steps of the CladeMap RNA workflow](figures/workflow.png)

The figure illustrates the workflow. The notebooks use the human brain RNA reference from our pediatric brain tumor study.

## Four steps

| Step | Design | Tutorial |
| --- | --- | --- |
| 1. Cell embedding | Select highly variable genes, adjust for dataset effects with Harmony and visualize the reference in UMAP. | [Cell embedding](tutorials/01_Cell_embedding.ipynb) |
| 2. Trajectory reconstruction | Use VIA to connect 150 milestones. Follow the shortest path from each non-root milestone to the neuroepithelial root. | [Trajectory reconstruction](tutorials/02_Trajectory_reconstruction.ipynb) |
| 3. Lineage regions | Compare shared path nodes with Jaccard similarity. Identify branch junctions, curate groups and draw boundaries around each lineage. | [Lineage regions](tutorials/03_Lineage_region_partitioning.ipynb) |
| 4. Query projection | Transfer cell labels with Scanpy ingest, locate cells relative to boundaries and estimate developmental stage from nearby reference cells. | [Query projection](tutorials/04_Query_projection.ipynb) |

A cell type describes the transferred annotation. A region describes a location on the tree. For cells outside all regions, the GGM analysis considers distance to a connecting segment and whether that transition occurs in the reference tree. A projection suggests a developmental resemblance and cannot establish a cell of origin.

## Getting started

From the repository root, create the suggested environment and open the notebooks in order.

```bash
conda env create -f environment.yml
conda activate clademap
jupyter lab tutorials
```

The notebooks use saved results so each step can be inspected independently. The two H5AD files contain the original unrotated UMAP coordinates and selected annotations for 481,836 reference cells and 100,517 query cells. Row numbers replace original indices. They contain no expression matrices. Building a new reference or running ingest requires full expression objects. See [data notes](example_data/README.md).

## Paper files

- [clademap](clademap) contains short functions for the main operations. [Human brain settings](configs/human_brain.yaml) record the study parameters and manual choices. Node IDs depend on this particular tree.
- [Original analysis](paper/README.md) links to the full graph construction, manual curation, projection and figure scripts. Use these files to trace decisions omitted from the short examples.
- [Figure 2](paper/generate_final_fig2_clademap.py) uses the original RNA display boundaries from group_data.pkl with alpha 0.28. [Tumor projection](paper/phgg_to_clademap.ipynb) uses eight curated groups from group_data_new.pkl with downstream alpha 0.05. The two sets serve different figures.

This is an untested research code release. The suggested environment combines dependencies from several sessions. The original projection used separately processed embeddings. Check that the reference and query representations are comparable before interpreting new mappings.
