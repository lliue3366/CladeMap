# Target figure identification

The supplied final image is not the RNA/ATAC-integrated tree.  It is consistent with the original `neuro_adata_stavia.ipynb` route because it contains:

- the original seven retained clade colours (G1, G3, G5, G6, G8, G9 and G10);
- dominant cell-type labels such as `neuroepithelial`, `APC(Astrocyte)`, `Radial glia`, `Gluta`, `IPC`, `GABA`, `ODC1` and `ODC2`;
- the original root-84 shortest-path reconstruction and original Jaccard clade grouping.

Within that notebook:

- cell 85 produces a black-background shared-edge image, but labels nodes with milestone IDs;
- cell 105 is the cell-type-labelled alpha-shape/clade plot and includes the clade legend;
- cell 107 is a related cell-type-labelled clade rendering without tumour points;
- cell 116 adds tumour points and a tumour legend.

Therefore the target workflow ends at **cell 105** for the reference-only CladeMap.  It does not require ATAC data or tumour projection data.
