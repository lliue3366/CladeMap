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

## How the steps connect

| Module | Operation | Output |
| --- | --- | --- |
| [Embedding](clademap/embedding.py) | Normalize counts, select reference HVGs and build the Harmony neighbor graph | PCA and UMAP coordinates |
| [Trajectory](clademap/trajectory.py) | Bundle VIA milestones, merge nearby nodes, refine the graph and run Dijkstra | Ordered paths to the root |
| [Lineage](clademap/lineage.py) | Cluster Jaccard profiles, trace representatives to shared edges, curate nodes and construct alpha shapes | Eight RNA reference regions and their dominant annotations |
| [Projection](clademap/projection.py) | Transfer labels, locate cells in regions and identify candidate transitions | Separate cell type, region and transition annotations |
| [Stage scoring](clademap/stage_score.py) | Weight ten reference neighbors by inverse UMAP distance | Relative developmental stage |

### Human brain reference

The [settings file](configs/human_brain.yaml) documents study choices. Functions retain their original values in code. The reference graph uses milestone 84 as its root and a manually selected exclusion disk. Step 3 shows how the longest paths were selected. The final RNA analysis uses the recorded representatives for groups G1 through G10, removes selected nodes from G5 and G10, and merges two pairs of groups. Node IDs and manual edits apply to this graph only.

### Candidate intermediate states

[Step 4](tutorials/04_Query_projection.ipynb) uses the original GGM cohort. The analysis rotates the query and reference geometry together by 45 degrees. Paths vote on transitions between adjacent lineages. The first 75th percentile selects frequently reused edges. The second selects nearby out-of-region cells by projection distance. Stage scores use the original unrotated coordinates.

### Scope

The examples reuse saved inputs. Full reconstruction requires annotated RNA expression objects and the fitted reference for ingest. The original projection used separately processed embeddings, so check their comparability before interpreting new mappings. This research code and suggested environment have not been tested end to end.
