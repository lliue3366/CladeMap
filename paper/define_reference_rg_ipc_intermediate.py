from __future__ import annotations

"""Define reference RG-IPC intermediate cells on the rotated CladeMap.

The script reproduces the original joint-center 45-degree counterclockwise
rotation, preserves the original reference celltype, and adds a strict
geometric intermediate-state annotation.
"""

import argparse
import json
import pickle
from collections import Counter
from pathlib import Path

import h5py
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shapely
from scipy.spatial import Delaunay
from shapely.geometry import MultiPoint
from shapely.ops import polygonize, unary_union


DEFAULT_REFERENCE = Path(
    "/home4/lx/all_wt_data/childhood_data/final_merged_rna_adata/"
    "neuro_all_wt_adata_final.h5ad"
)
DEFAULT_MAPPING_DIR = Path("/home4/lx/all_wt_data/stavia/mapping_plot_data")
DEFAULT_MAIN_EDGES = Path(
    "/home4/lx/all_wt_data/stavia/tumor_projection_to_clademap/ggm/"
    "main_branch_edges_with_reference_tree_transition_identity.csv"
)
DEFAULT_GGM_PROJECTION = Path(
    "/home4/lx/all_wt_data/stavia/tumor_projection_to_clademap/ggm/"
    "df_neoplastic_ggm_reference_tree_transition_projection.csv"
)
DEFAULT_OUTPUT = Path(
    "/home4/lx/all_wt_data/stavia/tumor_projection_to_clademap/"
    "reference_rg_ipc_intermediate"
)

ROTATION_ANGLE_DEGREES = 45.0
ALPHA = 0.05
GGM_DISTANCE_QUANTILE = 0.75
TARGET_BRANCH = "Radial glia_to_IPC"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, default=DEFAULT_REFERENCE)
    parser.add_argument("--mapping-dir", type=Path, default=DEFAULT_MAPPING_DIR)
    parser.add_argument("--main-edges", type=Path, default=DEFAULT_MAIN_EDGES)
    parser.add_argument("--ggm-projection", type=Path, default=DEFAULT_GGM_PROJECTION)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--projection-chunk-size", type=int, default=50000)
    return parser.parse_args()


def load_pickle(path: Path):
    with path.open("rb") as handle:
        return pickle.load(handle)


def decode_array(values: np.ndarray) -> np.ndarray:
    return np.asarray(
        [x.decode("utf-8") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in values],
        dtype=object,
    )


def read_reference_h5ad(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Read only names, celltype and UMAP, avoiding the 86-GB expression matrix."""
    with h5py.File(path, "r") as handle:
        cell_names = decode_array(handle["obs"]["_index"][:])
        group = handle["obs"]["celltype"]
        categories = decode_array(group["categories"][:])
        codes = group["codes"][:]
        celltypes = np.full(len(codes), "Missing", dtype=object)
        valid = codes >= 0
        celltypes[valid] = categories[codes[valid]]
        umap = handle["obsm"]["X_umap"][:].astype(np.float64, copy=False)
    if umap.shape != (len(cell_names), 2):
        raise ValueError(f"Unexpected X_umap shape: {umap.shape}")
    return cell_names, celltypes, umap


def joint_center(node_coords: dict, group_data: dict, ref_umap: np.ndarray):
    """Exact mean of nodes + all group points + all reference coordinates."""
    nodes = np.asarray(list(node_coords.values()), dtype=np.float64)
    groups = np.concatenate([np.asarray(v[0], float) for v in group_data.values()])
    n = len(nodes) + len(groups) + len(ref_umap)
    center = (nodes.sum(0) + groups.sum(0) + ref_umap.sum(0)) / n
    return (float(center[0]), float(center[1])), int(n), len(nodes), len(groups)


def rotate_xy(xy: np.ndarray, angle: float, center: tuple[float, float]) -> np.ndarray:
    """Exact vector form of the original rotate_coords implementation."""
    theta = np.deg2rad(angle)
    shifted = np.asarray(xy, float) - np.asarray(center)
    x_new = shifted[:, 0] * np.cos(theta) - shifted[:, 1] * np.sin(theta)
    y_new = shifted[:, 0] * np.sin(theta) + shifted[:, 1] * np.cos(theta)
    return np.column_stack((x_new + center[0], y_new + center[1]))


def alpha_shape(points: np.ndarray, alpha: float):
    """Same alpha-shape algorithm and alpha convention as the GGM notebook."""
    points = np.asarray(points, float)
    if len(points) < 3:
        return MultiPoint(list(points)).convex_hull
    tri = Delaunay(points)
    edges = set()
    for ia, ib, ic in tri.simplices:
        pa, pb, pc = points[ia], points[ib], points[ic]
        a, b, c = np.linalg.norm(pb-pa), np.linalg.norm(pc-pb), np.linalg.norm(pa-pc)
        s = (a+b+c) / 2.0
        area = max(np.sqrt(max(s*(s-a)*(s-b)*(s-c), 0.0)), 1e-10)
        circum_r = a*b*c / (4.0*area)
        if circum_r < 1.0/alpha:
            edges.update([(ia, ib), (ib, ic), (ic, ia)])
    lines = [(tuple(points[i]), tuple(points[j])) for i, j in edges]
    return unary_union(list(polygonize(lines)))


def dominant_lineages(group_data: dict, milestone_to_celltype: dict) -> dict[str, str]:
    result = {}
    for group, (_, nodes) in group_data.items():
        labels = [milestone_to_celltype[n] for n in nodes if n in milestone_to_celltype]
        result[group] = Counter(labels).most_common(1)[0][0] if labels else group
    return result


def clade_membership(rotated_umap: np.ndarray, shapes: dict):
    points = shapely.points(rotated_umap[:, 0], rotated_umap[:, 1])
    groups = list(shapes)
    code = np.zeros(len(points), dtype=np.uint16)
    for bit, group in enumerate(groups):
        code[shapely.intersects(shapes[group], points)] |= np.uint16(1 << bit)
    labels = np.full(len(points), "Unassigned", dtype=object)
    for value in np.unique(code[code != 0]):
        labels[code == value] = ";".join(
            group for bit, group in enumerate(groups) if value & (1 << bit)
        )
    return labels, code == 0


def ggm_cutoff(path: Path):
    df = pd.read_csv(path, usecols=["is_extra_clade", "projection_distance"])
    extra = df.loc[df["is_extra_clade"].astype(bool), "projection_distance"].dropna()
    return float(extra.quantile(GGM_DISTANCE_QUANTILE)), int(len(extra))


def transition_segments(path: Path, rotated_nodes: dict) -> pd.DataFrame:
    edges = pd.read_csv(path)
    use = edges.loc[
        edges["is_local_transition_edge"].astype(bool)
        & edges["is_allowed_branch_pair"].astype(bool)
        & edges["branch_pair"].notna()
    ].copy()
    for i, row in use.iterrows():
        n1, n2 = int(row["start_node"]), int(row["end_node"])
        use.loc[i, ["x1", "y1"]] = rotated_nodes[n1]
        use.loc[i, ["x2", "y2"]] = rotated_nodes[n2]
    use = use.reset_index(drop=True)
    if TARGET_BRANCH not in set(use["branch_pair"]):
        raise ValueError(f"Missing target branch: {TARGET_BRANCH}")
    return use


def project_chunked(points: np.ndarray, segments: pd.DataFrame, chunk_size: int):
    x1, y1 = segments["x1"].to_numpy(float), segments["y1"].to_numpy(float)
    dx = segments["x2"].to_numpy(float) - x1
    dy = segments["y2"].to_numpy(float) - y1
    denom = dx*dx + dy*dy
    n = len(points)
    best = np.empty(n, np.int16)
    distance = np.empty(n)
    qx_best, qy_best, t_best = np.empty(n), np.empty(n), np.empty(n)
    for start in range(0, n, chunk_size):
        stop = min(start+chunk_size, n)
        px, py = points[start:stop, 0, None], points[start:stop, 1, None]
        t = ((px-x1)*dx + (py-y1)*dy) / denom
        np.clip(t, 0.0, 1.0, out=t)
        qx, qy = x1+t*dx, y1+t*dy
        dist2 = (px-qx)**2 + (py-qy)**2
        local = np.argmin(dist2, axis=1)
        rows = np.arange(stop-start)
        best[start:stop] = local
        distance[start:stop] = np.sqrt(dist2[rows, local])
        qx_best[start:stop] = qx[rows, local]
        qy_best[start:stop] = qy[rows, local]
        t_best[start:stop] = t[rows, local]
    return best, distance, qx_best, qy_best, t_best


def plot_qc(outdir, umap, extra, candidate, shapes, lineage, segments, cutoff):
    mpl.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, ax = plt.subplots(figsize=(10.5, 8.5))
    terminal = ~extra
    ax.scatter(umap[terminal,0], umap[terminal,1], s=.25, c="#BDBDBD", alpha=.10,
               linewidths=0, rasterized=True, label=f"Terminal clade ({terminal.sum():,})")
    other = extra & ~candidate
    ax.scatter(umap[other,0], umap[other,1], s=.45, c="#777777", alpha=.20,
               linewidths=0, rasterized=True, label=f"Other extra-clade ({other.sum():,})")
    for group, shape in shapes.items():
        geoms = [shape] if shape.geom_type == "Polygon" else list(shape.geoms)
        for geom in geoms:
            x, y = geom.exterior.xy
            ax.plot(x, y, color="#333333", lw=1.0, alpha=.8)
        c = shape.centroid
        ax.text(c.x, c.y, f"{group}: {lineage[group]}", fontsize=7, ha="center")
    for _, row in segments.iterrows():
        target = row["branch_pair"] == TARGET_BRANCH
        ax.plot([row.x1,row.x2], [row.y1,row.y2], color="#D62728" if target else "#777777",
                lw=2.2 if target else .8, alpha=.95 if target else .3)
    ax.scatter(umap[candidate,0], umap[candidate,1], s=2, c="#E31A1C", alpha=.75,
               linewidths=0, rasterized=True,
               label=f"Reference RG–IPC intermediate ({candidate.sum():,})")
    ax.set(title=("Reference RG–IPC intermediate-state candidates\n"
                  f"45° CCW; extra-clade; nearest RG→IPC; distance ≤ {cutoff:.4f}"),
           xlabel="Rotated UMAP1", ylabel="Rotated UMAP2")
    ax.set_aspect("equal", adjustable="datalim")
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, markerscale=4)
    fig.tight_layout()
    fig.savefig(outdir/"reference_rg_ipc_intermediate_qc.pdf", transparent=True)
    fig.savefig(outdir/"reference_rg_ipc_intermediate_qc.png", dpi=400, transparent=True)
    plt.close(fig)


def main():
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    nodes = load_pickle(args.mapping_dir/"update_nodeid_to_coords.pkl")
    groups = load_pickle(args.mapping_dir/"group_data_new.pkl")
    milestone_ct = load_pickle(args.mapping_dir/"milestone_to_celltype.pkl")
    names, celltypes, raw = read_reference_h5ad(args.reference)

    center, center_n, n_nodes, n_group_points = joint_center(nodes, groups, raw)
    rotated = rotate_xy(raw, ROTATION_ANGLE_DEGREES, center)
    node_ids = list(nodes)
    node_xy = rotate_xy(np.asarray([nodes[n] for n in node_ids]), ROTATION_ANGLE_DEGREES, center)
    rotated_nodes = dict(zip(node_ids, map(tuple, node_xy)))
    rotated_groups = {g:(rotate_xy(np.asarray(v[0]), ROTATION_ANGLE_DEGREES, center),v[1])
                      for g,v in groups.items()}
    lineage = dominant_lineages(groups, milestone_ct)
    if lineage.get("G4") != "Radial glia" or lineage.get("G5") != "IPC":
        raise AssertionError(f"Expected G4=Radial glia, G5=IPC; got {lineage}")
    shapes = {g:alpha_shape(v[0], ALPHA) for g,v in rotated_groups.items()}
    clade_label, is_extra = clade_membership(rotated, shapes)

    segments = transition_segments(args.main_edges, rotated_nodes)
    cutoff, ggm_n = ggm_cutoff(args.ggm_projection)
    extra_idx = np.flatnonzero(is_extra)
    best, dist, qx, qy, frac = project_chunked(
        rotated[extra_idx], segments, args.projection_chunk_size
    )
    branch = segments.iloc[best]["branch_pair"].to_numpy(object)
    candidate_extra = (branch == TARGET_BRANCH) & (dist <= cutoff)
    candidate_idx = extra_idx[candidate_extra]
    candidate = np.zeros(len(names), bool)
    candidate[candidate_idx] = True

    branch_all = np.full(len(names), "", object)
    dist_all, qx_all, qy_all, frac_all = [np.full(len(names), np.nan) for _ in range(4)]
    branch_all[extra_idx], dist_all[extra_idx] = branch, dist
    qx_all[extra_idx], qy_all[extra_idx], frac_all[extra_idx] = qx, qy, frac
    final = np.full(len(names), "Terminal_clade_associated", object)
    final[is_extra] = "Unassigned_extra_clade"
    final[is_extra & (dist_all <= cutoff)] = "Other_reference_transition_candidate"
    final[candidate] = "Intermediate_Radial glia_to_IPC"

    result = pd.DataFrame({
        "cell_name": names, "original_celltype": celltypes,
        "raw_umap1": raw[:,0], "raw_umap2": raw[:,1],
        "rotated_umap1": rotated[:,0], "rotated_umap2": rotated[:,1],
        "Clade_Label": clade_label, "is_extra_clade": is_extra,
        "projected_branch_pair": branch_all, "projection_distance": dist_all,
        "projection_x": qx_all, "projection_y": qy_all,
        "fraction_on_segment": frac_all,
        "is_reference_rg_ipc_intermediate": candidate,
        "Final_Geometric_Label": final,
    })
    result.to_csv(args.output_dir/"reference_all_cells_rg_ipc_geometric_annotation.csv.gz",
                  index=False, compression="gzip")
    result.loc[candidate].to_csv(args.output_dir/"reference_rg_ipc_intermediate_cells.csv",
                                 index=False)
    by_ct = result.loc[candidate,"original_celltype"].value_counts().rename_axis(
        "original_celltype").reset_index(name="n_reference_rg_ipc_intermediate")
    totals = pd.Series(celltypes).value_counts()
    by_ct["n_all_reference_celltype"] = by_ct.original_celltype.map(totals)
    by_ct["fraction_within_original_celltype"] = (
        by_ct.n_reference_rg_ipc_intermediate/by_ct.n_all_reference_celltype
    )
    by_ct.to_csv(args.output_dir/"reference_rg_ipc_intermediate_by_original_celltype.tsv",
                 sep="\t", index=False)
    segments.to_csv(args.output_dir/"rotated_allowed_transition_segments.csv", index=False)

    target_dist = dist[branch == TARGET_BRANCH]
    summary = {
        "reference_file": str(args.reference), "n_reference_cells": int(len(names)),
        "rotation_angle_degrees_counterclockwise": ROTATION_ANGLE_DEGREES,
        "rotation_center_x": center[0], "rotation_center_y": center[1],
        "rotation_center_total_coordinate_count": center_n,
        "rotation_center_components": {"trajectory_nodes": n_nodes,
            "clade_boundary_points": n_group_points, "reference_cells": len(names)},
        "alpha": ALPHA, "clade_to_lineage": lineage, "rg_clade": "G4", "ipc_clade": "G5",
        "n_terminal_clade_associated": int((~is_extra).sum()),
        "n_extra_clade": int(is_extra.sum()), "extra_clade_fraction": float(is_extra.mean()),
        "target_branch": TARGET_BRANCH, "ggm_distance_cutoff_quantile": GGM_DISTANCE_QUANTILE,
        "ggm_extra_clade_cells_used_to_reproduce_cutoff": ggm_n,
        "fixed_absolute_distance_cutoff_from_ggm": cutoff,
        "n_extra_clade_nearest_rg_ipc_before_distance_filter": int((branch==TARGET_BRANCH).sum()),
        "n_reference_rg_ipc_intermediate": int(candidate.sum()),
        "reference_rg_ipc_intermediate_fraction_all_cells": float(candidate.mean()),
        "reference_rg_ipc_intermediate_fraction_extra_clade": float(candidate.sum()/max(is_extra.sum(),1)),
        "rg_ipc_nearest_branch_distance_quantiles": {
            str(q):float(np.quantile(target_dist,q)) for q in [0,.25,.5,.75,.9,.95,1]
        },
    }
    with (args.output_dir/"reference_rg_ipc_intermediate_summary.json").open("w") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    plot_qc(args.output_dir, rotated, is_extra, candidate, shapes, lineage, segments, cutoff)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
