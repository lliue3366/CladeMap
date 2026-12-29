#!/usr/bin/env python3
"""Generate a 45-degree rotated, borderless CladeMap with readable labels."""
from __future__ import annotations

import argparse
import json
import os
import pickle
import sys
from pathlib import Path

PYTHON = "/home/lx/.conda/envs/new_via/bin/python"
if Path(sys.executable).resolve() != Path(PYTHON).resolve():
    os.execv(PYTHON, [PYTHON, *sys.argv])

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-rotated-clademap")

import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.spatial import Delaunay
from shapely.geometry import MultiPoint
from shapely.ops import polygonize, unary_union

DATA = Path("/home4/lx/all_wt_data/stavia/mapping_plot_data")
DEFAULT_OUT = Path("/home4/lx/pbt_emb_ori_resluts/fig2_clademap")


def load_pickle(name):
    with open(DATA / name, "rb") as handle:
        return pickle.load(handle)


def rotate_xy(x, y, angle_degrees, center):
    theta = np.deg2rad(angle_degrees)
    shifted_x, shifted_y = x - center[0], y - center[1]
    return (
        shifted_x * np.cos(theta) - shifted_y * np.sin(theta) + center[0],
        shifted_x * np.sin(theta) + shifted_y * np.cos(theta) + center[1],
    )


def alpha_shape(points, alpha):
    if len(points) < 3:
        return MultiPoint(list(points)).convex_hull
    triangulation = Delaunay(points)
    edges = set()
    for ia, ib, ic in triangulation.simplices:
        pa, pb, pc = points[ia], points[ib], points[ic]
        a, b, c = np.linalg.norm(pb-pa), np.linalg.norm(pc-pb), np.linalg.norm(pa-pc)
        s = (a+b+c) / 2.0
        area = max(np.sqrt(s*(s-a)*(s-b)*(s-c)), 1e-10)
        if a*b*c/(4.0*area) < 1.0/alpha:
            edges.update([(ia, ib), (ib, ic), (ic, ia)])
    segments = [(tuple(points[i]), tuple(points[j])) for i, j in edges]
    return unary_union(list(polygonize(segments)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--rotation", type=float, default=45.0)
    parser.add_argument("--label-size", type=float, default=12.0)
    parser.add_argument("--no-milestone-labels", action="store_true",
                        help="Do not draw milestone text labels")
    parser.add_argument("--stem", default="Fig2g_CladeMap_rotated45_readable_labels")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    node_xy = load_pickle("update_nodeid_to_coords.pkl")
    milestones = load_pickle("milestones_150.pkl")
    milestone_xy = np.asarray(load_pickle("milestone_coords.pkl"), dtype=float)
    milestone_groups = load_pickle("non84_milestone_cluster_1_dict.pkl")
    milestone_celltypes = load_pickle("milestone_to_celltype.pkl")
    group_data = load_pickle("group_data.pkl")
    all_paths = load_pickle("all_paths.pkl")
    with open(DATA / "group_color_map.json") as handle:
        group_colors = json.load(handle)
    query_umap = pd.read_csv(DATA / "query_umap_array.csv")

    all_x = [xy[0] for xy in node_xy.values()]
    all_y = [xy[1] for xy in node_xy.values()]
    for coords, _ in group_data.values():
        all_x.extend(coords[:, 0]); all_y.extend(coords[:, 1])
    all_x.extend(query_umap.iloc[:, 0]); all_y.extend(query_umap.iloc[:, 1])
    center = (float(np.mean(all_x)), float(np.mean(all_y)))

    rotated_nodes = {
        node: rotate_xy(x, y, args.rotation, center)
        for node, (x, y) in node_xy.items()
    }
    rotated_milestones = np.asarray([
        rotate_xy(x, y, args.rotation, center) for x, y in milestone_xy
    ])
    rotated_groups = {
        group: (np.asarray([rotate_xy(x, y, args.rotation, center) for x, y in coords]), nodes)
        for group, (coords, nodes) in group_data.items()
    }

    clade_colors = {
        "G1":"red", "G3":"blue", "G5":"purple", "G6":"brown",
        "G8":"cyan", "G9":"yellow", "G10":"magenta",
    }
    fig = plt.figure(figsize=(14, 10))
    ax = fig.add_axes([0.02, 0.02, 0.82, 0.96])

    for _, _, path in all_paths:
        if path is not None:
            coords = [rotated_nodes[node] for node in path]
            ax.plot([p[0] for p in coords], [p[1] for p in coords],
                    color="brown", linewidth=1.35, alpha=0.46, zorder=1)

    for group, (coords, _) in rotated_groups.items():
        shape = alpha_shape(coords, 0.28)
        geometries = ([shape] if shape.geom_type == "Polygon" else
                      list(shape.geoms) if shape.geom_type == "MultiPolygon" else [])
        for geometry in geometries:
            x, y = geometry.exterior.xy
            ax.plot(x, y, color=clade_colors[group], linewidth=2.2,
                    alpha=0.88, zorder=2)

    if not args.no_milestone_labels:
        for node, (x, y) in zip(milestones, rotated_milestones):
            color = "gray"
            for group, nodes in milestone_groups.items():
                if node in nodes:
                    color = group_colors[group]
                    break
            label = milestone_celltypes.get(node, str(node))
            text = ax.text(x, y, label, fontsize=args.label_size, color=color,
                           ha="center", va="center", zorder=4)
            text.set_path_effects([
                path_effects.Stroke(linewidth=1.6, foreground="white", alpha=0.92),
                path_effects.Normal(),
            ])

    handles = [
        Line2D([0], [0], color=color, linewidth=3, label=group)
        for group, color in clade_colors.items()
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1),
              fontsize=12, frameon=False, handlelength=1.6,
              labelspacing=0.35, borderaxespad=0)
    ax.set_aspect("equal")
    ax.set_axis_off()
    fig.patch.set_visible(False)
    ax.patch.set_visible(False)

    for artist in fig.findobj():
        setter = getattr(artist, "set_rasterized", None)
        if setter:
            try:
                setter(False)
            except (TypeError, AttributeError):
                pass

    for extension in ("pdf", "svg"):
        fig.savefig(
            args.output_dir / f"{args.stem}.{extension}", transparent=True,
            bbox_inches="tight", pad_inches=0.04, facecolor="none", edgecolor="none",
        )
    metadata = {
        "rotation_degrees_counterclockwise": args.rotation,
        "rotation_center": center,
        "label_size": args.label_size,
        "alpha_shape": 0.28,
        "milestone_count": len(milestones),
        "label_content": ("none" if args.no_milestone_labels else
                          "dominant cell type for every milestone"),
        "formats": ["pdf", "svg"],
    }
    (args.output_dir / f"{args.stem}_manifest.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    plt.close(fig)


if __name__ == "__main__":
    main()
