from pathlib import Path
import json
import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy.spatial import cKDTree
from scipy.stats import pearsonr
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

base = Path(__file__).resolve().parent
results = base / "results"
plots = results / "plot"
plots.mkdir(parents=True, exist_ok=True)
mapping = Path("/home4/lx/all_wt_data/stavia/mapping_plot_data")
coords_file = Path("/home4/lx/pbt_development_origin/MB_origin/part1_mb_projection_landscape/mb_in_clade_coords.csv")
joint_file = Path("/home4/lx/tumor_projection/mb_adata.h5ad")
ref_file = Path("/home4/lx/all_wt_data/childhood_data/final_merged_rna_adata/neuro_all_wt_adata_final.h5ad")
merged_file = Path("/home4/lx/tumor_projection/ref_tumor_adata_merge.h5ad")
# This file supplies expression only, never labels, coordinates or pseudotime.
expression_file = Path("/home4/lx/tumor_projection/per_tumor_query_adata/mb_adata_2.h5ad")
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 9})

# 1. Recover cell IDs from the original joint-projection row numbers.
in_clade = pd.read_csv(coords_file, index_col=0)
global_rows = in_clade.index.to_numpy(dtype=int)
cellmap = pd.read_csv(mapping / "query_umap_array_cellnames.csv", index_col=0)
all_coords = pd.read_csv(mapping / "query_umap_array.csv").to_numpy()
tumor_type = pd.read_csv(mapping / "tumor_type.csv").iloc[:, 0]
assert len(cellmap) == len(all_coords) == len(tumor_type)
assert np.allclose(cellmap.to_numpy(), all_coords, atol=2e-6, rtol=0)
assert in_clade.index.is_unique and len(in_clade) == 25629
assert tumor_type.iloc[global_rows].eq("MB").all()
cell_ids = cellmap.index[global_rows].astype(str)
assert cell_ids.is_unique
with h5py.File(joint_file, "r") as f:
    joint_obs = read_elem(f["obs"])
    joint_genes = read_elem(f["var"]).index
    row_ids = joint_obs.index.get_indexer(cell_ids)
    assert (row_ids >= 0).all()
    joint_coords = f["obsm/X_umap"][:][row_ids]
    meta = joint_obs.loc[cell_ids].copy()
assert np.allclose(joint_coords, all_coords[global_rows], atol=2e-6, rtol=0)
meta["global_projection_row"] = global_rows
meta["Clade_Label"] = in_clade["Clade_Label"].to_numpy()
meta["celltype"] = meta["celltype"].astype(str).replace({"neuroepithelial": "Neuroepithelial"})
meta[["joint_umap_1", "joint_umap_2"]] = joint_coords
meta[["clade_display_x", "clade_display_y"]] = in_clade[["UMAP_1", "UMAP_2"]].to_numpy()

# 2. Verify the reference, then transfer its ordinal age score using 10 neighbors.
# Use unrotated joint UMAP coordinates; the CSV contains rotated display positions.
with h5py.File(ref_file, "r") as f:
    ref_obs = read_elem(f["obs"])
    ref_coords = f["obsm/X_umap"][:]
with h5py.File(merged_file, "r") as f:
    merged_obs = read_elem(f["obs"])
    normal = merged_obs["source"].astype(str).eq("wt").to_numpy()
    assert np.array_equal(merged_obs.index[normal], ref_obs.index)
    assert np.array_equal(f["obsm/X_umap"][:][normal], ref_coords)
del merged_obs
stages = ["pcw4", "pcw6", "pcw8", "pcw10", "pcw12", "pcw14", "pcw18", "pcw21",
          "infant", "childhood", "adolescence", "adult"]
stages = [s for s in stages if s in ref_obs["age_group"].astype(str).unique()]
stage_map = {stage: 10 * (i + 1) for i, stage in enumerate(stages)}
ref_stage = ref_obs["age_group"].astype(str).map(stage_map).to_numpy(dtype=float)
assert np.isfinite(ref_stage).all() and np.isfinite(ref_coords).all()
distances, neighbors = cKDTree(ref_coords).query(joint_coords, k=10)
weights = 1 / (distances + 1e-6)
weights /= weights.sum(axis=1, keepdims=True)
meta["tumor_pseudotime"] = (ref_stage[neighbors] * weights).sum(axis=1)
meta["nearest_ref_distance"] = distances[:, 0]
meta["mean_10_ref_distance"] = distances.mean(axis=1)
assert np.isfinite(meta["tumor_pseudotime"]).all()
meta.index.name = "cell_id"
meta.to_csv(results / "mb_in_clade_joint_pseudotime.csv")
counts = meta["celltype"].value_counts().rename_axis("celltype").reset_index(name="n_cells")
counts["percent"] = 100 * counts["n_cells"] / len(meta)
counts.to_csv(results / "celltype_counts.csv", index=False)
pd.DataFrame(list(stage_map.items()), columns=["age_group", "stage_score"]).to_csv(
    results / "reference_stage_scores.csv", index=False)
print("Selected cells:", len(meta), flush=True)
print(counts.to_string(index=False), flush=True)

# 3. Keep the original gene universe and X values, aligned strictly by cell ID.
# Reading only obs/var/UMAP avoids loading large graphs embedded in the H5AD files.
with h5py.File(expression_file, "r") as f:
    expression_obs = read_elem(f["obs"])
    genes = read_elem(f["var"]).index
assert genes.is_unique and expression_obs.index.is_unique
expression_rows = expression_obs.index.get_indexer(cell_ids)
assert (expression_rows >= 0).all()
common_genes = joint_genes.intersection(genes, sort=False)
joint_columns = joint_genes.get_indexer(common_genes)
expression_columns = genes.get_indexer(common_genes)
max_expression_difference = 0.0
analysis_summary = []

for lineage in ["Gluta", "IPC"]:
    selected = meta["celltype"].eq(lineage).to_numpy()
    lineage_meta = meta.loc[selected].copy()
    bins, edges = pd.cut(lineage_meta["tumor_pseudotime"], bins=20, labels=False, retbins=True)
    lineage_meta["pseudotime_bin"] = bins
    lineage_meta.to_csv(results / f"{lineage}_cells.csv")
    bin_counts = np.bincount(bins.to_numpy(), minlength=20)
    bin_info = pd.DataFrame({"bin": np.arange(20), "left": edges[:-1], "right": edges[1:],
                             "n_cells": bin_counts})
    bin_info["mean_pseudotime"] = lineage_meta.groupby("pseudotime_bin")["tumor_pseudotime"].mean()
    bin_info["low_cell_count"] = bin_info["n_cells"] < 20
    bin_info.to_csv(results / f"{lineage}_bin_counts.csv", index=False)
    fig, ax = plt.subplots(figsize=(5.2, 2.5))
    ax.bar(np.arange(20), bin_counts, color=np.where(bin_counts < 20, "#c86856", "#438eaf"))
    ax.set(xlabel="Projected pseudotime bin", ylabel="Cells", title=f"{lineage} bin coverage")
    ax.set_xticks(np.arange(20))
    ax.tick_params(axis="x", labelsize=7)
    fig.tight_layout()
    fig.savefig(plots / f"{lineage}_bin_coverage.pdf", transparent=True)
    plt.close(fig)
    detected = np.zeros(len(genes), dtype=np.int64)
    sums = np.zeros((20, len(genes)), dtype=np.float64)
    rows = expression_rows[selected]
    joint_rows = row_ids[selected]
    order = np.argsort(rows)
    # HDF5 fancy indexing requires increasing row indices.
    with h5py.File(expression_file, "r") as expr, h5py.File(joint_file, "r") as joint:
        for start in range(0, len(order), 512):
            take = order[start:start + 512]
            block = expr["X"][rows[take], :]
            assert np.isfinite(block).all()
            detected += (block > 0).sum(axis=0)
            local_bins = bins.to_numpy()[take]
            for b in np.unique(local_bins):
                sums[b] += block[local_bins == b].sum(axis=0, dtype=np.float64)
            sorted_joint = np.argsort(joint_rows[take])
            old = joint["X"][joint_rows[take][sorted_joint], :][:, joint_columns]
            diff = np.max(np.abs(old - block[sorted_joint][:, expression_columns]))
            max_expression_difference = max(max_expression_difference, float(diff))
    assert max_expression_difference < 1e-6, "Expression differs between the two sources."
    fraction = detected / len(rows)
    keep = (fraction > 0.1) & (fraction < 0.9)
    pd.DataFrame({"gene": genes, "expressing_fraction": fraction, "tested_coverage": keep}).to_csv(
        results / f"{lineage}_gene_expression_coverage.csv", index=False)
    occupied = bin_counts > 0
    binned = pd.DataFrame(sums[occupied][:, keep] / bin_counts[occupied, None],
                          index=np.flatnonzero(occupied), columns=genes[keep])
    binned.index.name = "bin"
    binned.to_csv(results / f"{lineage}_binned_expression.csv")
    records = []
    for gene in binned.columns:
        values = binned[gene].to_numpy()
        if np.std(values) == 0:
            continue
        r, p = pearsonr(binned.index.to_numpy(), values)
        records.append({"gene": gene, "pearson_r": r, "p_value": p})
    stats = pd.DataFrame(records)
    stats["fdr_bh"] = multipletests(stats["p_value"], method="fdr_bh")[1]
    stats["direction"] = np.where(stats["pearson_r"] > 0, "increasing", "decreasing")
    stats["selected_original_threshold"] = (stats["pearson_r"].abs() > 0.6) & (stats["p_value"] < 0.001)
    stats["selected_fdr_005"] = (stats["pearson_r"].abs() > 0.6) & (stats["fdr_bh"] < 0.05)
    stats = stats.sort_values("pearson_r", ascending=False)
    stats.to_csv(results / f"{lineage}_all_gene_correlations.csv", index=False)
    dynamic = stats.loc[stats["selected_original_threshold"]]
    dynamic.to_csv(results / f"{lineage}_dynamic_genes.csv", index=False)
    dynamic.loc[dynamic["pearson_r"] > 0].to_csv(results / f"{lineage}_up_genes.csv", index=False)
    dynamic.loc[dynamic["pearson_r"] < 0].sort_values("pearson_r").to_csv(
        results / f"{lineage}_down_genes.csv", index=False)
    stats.loc[stats["selected_fdr_005"]].to_csv(results / f"{lineage}_dynamic_genes_fdr005.csv", index=False)
    analysis_summary.append({"lineage": lineage, "cells": len(rows), "expression_genes": len(genes),
        "coverage_pass": int(keep.sum()), "tested_genes": len(stats), "occupied_bins": int(occupied.sum()),
        "bins_under_20_cells": int((bin_counts < 20).sum()),
        "up_genes": int((dynamic["pearson_r"] > 0).sum()),
        "down_genes": int((dynamic["pearson_r"] < 0).sum()),
        "fdr005_dynamic_genes": int(stats["selected_fdr_005"].sum())})
    print(analysis_summary[-1], flush=True)

    fig, ax = plt.subplots(figsize=(4.8, 2.6))
    ax.hist(fraction, bins=50, color="#438eaf", edgecolor="white", linewidth=0.3)
    ax.axvline(0.1, color="#b44d43", ls="--", lw=1)
    ax.axvline(0.9, color="#b44d43", ls="--", lw=1)
    ax.set(xlabel="Fraction of cells expressing a gene", ylabel="Genes", title=lineage)
    fig.tight_layout()
    fig.savefig(plots / f"{lineage}_expression_coverage.pdf", transparent=True)
    plt.close(fig)

    if len(dynamic):
        heat = binned[dynamic["gene"]].T
        z = heat.sub(heat.mean(axis=1), axis=0).div(heat.std(axis=1), axis=0)
        z = z.iloc[np.argsort(np.argmax(z.to_numpy(), axis=1), kind="stable")]
        z.to_csv(results / f"{lineage}_cascade_zscores.csv")
        highlights = ["CDK6", "MEG3", "NRCAM", "ATF4"] if lineage == "Gluta" else ["CDK4", "MEG3"]
        fig, ax = plt.subplots(figsize=(5.6, 6))
        sns.heatmap(z, ax=ax, cmap="RdBu_r", center=0, yticklabels=False,
                    xticklabels=True, rasterized=False, cbar_kws={"label": "Z-score", "shrink": 0.65})
        ax.collections[0].colorbar.solids.set_rasterized(False)
        tick_rows = [i for i, g in enumerate(z.index) if g in highlights]
        ax.set_yticks(np.array(tick_rows) + 0.5)
        ax.set_yticklabels(z.index[tick_rows], rotation=0, fontsize=8)
        ax.set(xlabel="Projected pseudotime bins", ylabel=f"Genes (n={len(z)})",
               title=f"{lineage} dynamic genes | joint projection")
        ax.tick_params(axis="x", rotation=0, labelsize=7)
        fig.tight_layout()
        fig.savefig(plots / f"{lineage}_dynamic_cascade_heatmap.pdf", transparent=True, bbox_inches="tight")
        fig.savefig(plots / f"{lineage}_dynamic_cascade_heatmap.png", dpi=160, bbox_inches="tight")
        plt.close(fig)

pd.DataFrame(analysis_summary).to_csv(results / "dynamic_gene_summary.csv", index=False)
audit = {"in_clade_cells": len(meta), "reference_cells": len(ref_obs),
         "reference_identical_to_joint_projection": True, "expression_genes": len(genes),
         "expression_shared_genes_checked": len(common_genes),
         "expression_comparison_cells": "All selected Gluta and IPC cells",
         "max_shared_expression_difference": max_expression_difference,
         "coords_file": str(coords_file), "joint_projection_file": str(joint_file),
         "reference_file": str(ref_file), "expression_only_file": str(expression_file),
         "pseudotime_method": "10 nearest reference UMAP cells; 1/(distance+1e-6) weighted ordinal age score",
         "dynamic_method": "20 equal-width bins; Pearson(bin index, bin mean X); 0.1<coverage<0.9; abs(r)>0.6; p<0.001"}
(results / "analysis_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
print("Saved:", results, flush=True)
