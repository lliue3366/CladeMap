# CladeMap

CladeMap reconstructs developmental trajectories from single-cell reference atlases, defines lineage regions based on shared differentiation paths, and maps query cells onto the resulting tree. It also identifies candidate intermediate states along the paths connecting adjacent regions.

![CladeMap workflow from cell embedding and trajectory reconstruction to path clustering, lineage regions and query projection](figures/workflow.png)

## Installation

Download or clone the repository. From the repository root, run the following commands to open the tutorials in JupyterLab.

```bash
conda create -n clademap-demo python=3.12 pip
conda activate clademap-demo
python -m pip install jupyterlab scanpy==1.11.4 anndata==0.12.2 shapely==2.0.7
jupyter lab tutorials
```

Use AnnData 0.12.2 for the supplied H5AD files. The original VIA workflow has a separate [environment](environment.yml) with [older dependencies](requirements.txt).

## Tutorials

Each notebook runs independently using saved data from our study of human brain development and pediatric brain tumors.

| Step | What you can run with the example data |
| --- | --- |
| [01 · Cell embedding](tutorials/01_Cell_embedding.ipynb) | Visualize annotated reference cells using saved UMAP coordinates. |
| [02 · Trajectory reconstruction](tutorials/02_Trajectory_reconstruction.ipynb) | Explore 149 precomputed paths from individual milestones to the neuroepithelial root. |
| [03 · Lineage region partitioning](tutorials/03_Lineage_region_partitioning.ipynb) | Cluster paths by Jaccard similarity profiles and apply the study’s recorded grouping and curation decisions to draw eight lineage regions. |
| [04 · Query projection](tutorials/04_Query_projection.ipynb) | Estimate developmental stage for previously mapped cells and identify candidate intermediate states in ganglioglioma. |

## Code structure

| Module | Function |
| --- | --- |
| [embedding.py](clademap/embedding.py) | Preprocess expression data and build a UMAP using Harmony-adjusted principal components. |
| [trajectory.py](clademap/trajectory.py) | Reconstruct trajectories with VIA, refine the graph and compute shortest paths to the root. |
| [lineage.py](clademap/lineage.py) | Group paths, locate branch junctions and delineate lineage regions. |
| [projection.py](clademap/projection.py) | Transfer cell type labels with Scanpy ingest, assign cells to regions and identify candidate transitions. |
| [stage_score.py](clademap/stage_score.py) | Estimate relative developmental stage from nearby reference cells. |
| [visualization.py](clademap/visualization.py) | Plot lineage boundaries and projected query cells. |

[configs/human_brain.yaml](configs/human_brain.yaml) documents the settings used in our study. When adapting the code to another atlas, review the graph-specific node IDs, manual edits and allowed transitions in the modules.

## Example data

The [example data](example_data/README.md) include UMAP coordinates and annotations for 481,836 reference cells and 100,517 query cells, along with saved paths and lineage regions. The H5AD files omit expression matrices. To build a new reference or map new cells, supply the expression data described in tutorials 01 and 04 and check that reference and query embeddings are comparable.
