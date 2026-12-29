# CladeMap

CladeMap maps query cells onto a developmental reference tree. It groups paths by the nodes they share and draws boundaries around lineage regions. Cells along the connections between regions can then be examined as candidate intermediate states.

![CladeMap workflow from cell embedding and trajectory reconstruction to path clustering, lineage regions and query projection](figures/workflow.png)

## Tutorials

The four notebooks use the human brain RNA reference and pediatric brain tumor data from our study. Each opens independently using saved data.

| Tutorial | What you can run |
| --- | --- |
| [1. Cell embedding](tutorials/01_Cell_embedding.ipynb) | Plot the saved UMAP of 481,836 reference cells by cell type. |
| [2. Trajectory reconstruction](tutorials/02_Trajectory_reconstruction.ipynb) | Inspect 149 saved shortest paths from non-root milestones to the neuroepithelial root. |
| [3. Lineage regions](tutorials/03_Lineage_region_partitioning.ipynb) | Cluster paths by their Jaccard similarity profiles. Use the recorded groups and manual edits to draw eight lineage regions. |
| [4. Query projection](tutorials/04_Query_projection.ipynb) | Score 100,517 previously mapped cells by developmental stage and identify candidate intermediate states in the ganglioglioma (GGM) cohort. |

## Run the examples

From the repository root, create a separate environment for the notebooks.

```bash
conda create -n clademap-demo python=3.12 pip
conda activate clademap-demo
python -m pip install jupyterlab scanpy==1.11.4 anndata==0.12.2 shapely==2.0.7
jupyter lab tutorials
```

The [example H5AD files](example_data/README.md) contain UMAP coordinates and annotations only. The examples use AnnData 0.12.2 because versions 0.10.9 and 0.11.4 cannot read the empty `raw` field in these files.

## From expression data to lineage regions

The full workflow requires preprocessed or raw expression data, depending on the starting step. The notebooks show calls for full datasets in Markdown examples. The [research environment](environment.yml) uses [older dependencies](requirements.txt) for the original VIA workflow.

| Module | Role in the study |
| --- | --- |
| [Embedding](clademap/embedding.py) | Normalize counts, select highly variable genes and compute PCA. Use 15 Harmony-adjusted components to build the UMAP neighbor graph. |
| [Trajectory](clademap/trajectory.py) | Run VIA on 30 original PCs, bundle 150 milestones on the UMAP, refine the graph and compute shortest paths to the root. |
| [Lineage](clademap/lineage.py) | Find shared edges, identify branch junctions and construct lineage boundaries using alpha shapes. |
| [Projection](clademap/projection.py) | Transfer cell types with Scanpy ingest and annotate each cell by its position relative to the regions and connecting paths. |
| [Stage scoring](clademap/stage_score.py) | Estimate relative stage from the ten nearest reference cells, weighted by inverse distance in the original UMAP. |
| [Visualization](clademap/visualization.py) | Plot lineage boundaries with optional query cells. |

### Adapting the human brain reference

The [settings file](configs/human_brain.yaml) documents parameters defined in the code. The root milestone (84), graph exclusion disk, representative milestones, group edits and allowed transitions are specific to this reference. Revisit these choices when rebuilding the graph or using another atlas.

The study processed reference and query embeddings separately. Check that their coordinates are comparable before interpreting new projections. A transferred cell type describes transcriptional resemblance, while a lineage region describes a position on the tree. Neither establishes a cell of origin.

### Candidate intermediate states

For the GGM analysis, CladeMap rotates the reference and query coordinates together by 45°. It retains edges at or above the 75th percentile of path reuse. Paths vote on which adjacent lineages each edge connects. For cells outside all regions, CladeMap identifies the nearest transition segment and flags candidates at or below the cohort’s 75th percentile of projection distance.
