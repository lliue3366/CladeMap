#!/usr/bin/env python3
"""Redraw the existing MB projection with the pHGG/pLGG v8 CladeMap frame.

The MB cell selection, saved display coordinates, color, point size, and point
alpha are unchanged from ``plot_mb_projection_internal_labels.py``. Only the
reference CladeMap presentation is replaced by the bold pHGG/pLGG v8 style:
bold paths and boundaries, external Arial Bold labels, no title, and no legend.
"""

import os

os.environ.setdefault("MPLCONFIGDIR", "/home/lx/.config/matplotlib")

from pathlib import Path
from collections import Counter
import argparse
import hashlib
import json
import pickle
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex
import numpy as np
import pandas as pd
from scipy.spatial import Delaunay
from shapely.geometry import MultiPoint
from shapely.ops import polygonize, unary_union


PROJECT = Path(
    "/home4/lx/pbt_development_origin/MB_origin/part1_mb_projection_landscape"
)
DEFAULT_OUTPUT = Path("/home4/lx/pbt_development_origin/MB_origin/malignant_only_reanalysis/part1_projection_clademap")
CELL_CSV = Path("/home4/lx/pbt_development_origin/MB_origin/malignant_only_reanalysis/inputs/mb_malignant_within_clade_coords.csv")
MB_H5AD = Path("/home4/lx/pbt_development_origin/MB_origin/malignant_only_reanalysis/inputs/mb_malignant_only_projected.h5ad")
MAP_DIR = Path("/home4/lx/all_wt_data/stavia/mapping_plot_data")
MB_SOURCE_SCRIPT = (
    PROJECT
    / "clade_internal_labels_22pt"
    / "plot_mb_projection_internal_labels.py"
)
PHGG_STYLE_SOURCE = Path(
    "/home4/lx/pbt_development_origin/glioma_origin/phgg_plgg_compare/"
    "phgg_plgg_umap_plot_1/plot_phgg_plgg_projection_bold_v8.py"
)

# MB tumor-cell rendering is intentionally unchanged.
MB_COLOR = "#9467bd"
MB_CELL_SIZE = 2.6
MB_CELL_ALPHA = 0.62
EXPECTED_MB_CELLS = 25_181

# pHGG/pLGG v8 CladeMap frame settings.
CLADE_ALPHA = 0.05
REFERENCE_PATH_LINEWIDTH = 1.8
REFERENCE_PATH_ALPHA = 0.62
CLADE_BOUNDARY_LINEWIDTH = 3.0
CLADE_BOUNDARY_ALPHA = 0.95
LABEL_FONT_SIZE = 30
ODC1_COLOR = "#A68A00"
BOUNDARY_COLOR_OVERRIDES = {"G9": ODC1_COLOR}

# Label coordinates in the pHGG/pLGG v8 display coordinate system. They are
# translated automatically into the unchanged MB display coordinate system.
PHGG_ROTATION_CENTER = np.array([8.901249914847824, 1.381738068843968])
PHGG_FRAME_LABELS = [
    ("G1", "Neuroepithelial", (8.0, 15.9), "#B33535"),
    ("G4", "Radial glia", (10.7, 10.9), "#996400"),
    ("G10", "Astrocyte", (2.15, 11.5), "#A3369B"),
    ("G9", "ODC1", (-2.45, 5.85), ODC1_COLOR),
    ("G8", "ODC2", (1.0, -9.65), "#12818A"),
    ("G3", "Gluta", (8.4, -11.25), "#304CB0"),
    ("G5", "IPC", (17.0, 7.85), "#7A3590"),
    ("G6:IPC", "IPC", (21.8, 0.15), "#8B3F3F"),
    ("G6:GABA", "GABA", (17.8, -7.15), "#8B3F3F"),
]


def load_pickle(name):
    with (MAP_DIR / f"{name}.pkl").open("rb") as handle:
        return pickle.load(handle)


def read_h5_column(obj):
    if isinstance(obj, h5py.Dataset):
        return obj.asstr()[:] if obj.dtype.kind in "OSU" else obj[:]
    codes = obj["codes"][:]
    assert (codes >= 0).all()
    return read_h5_column(obj["categories"])[codes]


def rotate(points, center):
    """The same 45-degree transform used to create mb_in_clade_coords.csv."""
    points = np.asarray(points)
    x = points[..., 0] - center[0]
    y = points[..., 1] - center[1]
    angle = np.deg2rad(45)
    return np.stack(
        [
            x * np.cos(angle) - y * np.sin(angle) + center[0],
            x * np.sin(angle) + y * np.cos(angle) + center[1],
        ],
        axis=-1,
    )


def rotation_frame_translation(source_center, target_center):
    """Constant shift between equal-angle rotations about different centers."""
    angle = np.deg2rad(45)
    matrix = np.array(
        [[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]]
    )
    source_offset = source_center - source_center @ matrix.T
    target_offset = target_center - target_center @ matrix.T
    return target_offset - source_offset


def alpha_shape(points, alpha=CLADE_ALPHA):
    if len(points) < 3:
        return MultiPoint(list(points)).convex_hull
    edges = set()
    for ia, ib, ic in Delaunay(points).simplices:
        pa, pb, pc = points[ia], points[ib], points[ic]
        a = np.linalg.norm(pb - pa)
        b = np.linalg.norm(pc - pb)
        c = np.linalg.norm(pa - pc)
        semiperimeter = (a + b + c) / 2
        area = max(
            np.sqrt(
                max(
                    semiperimeter
                    * (semiperimeter - a)
                    * (semiperimeter - b)
                    * (semiperimeter - c),
                    0,
                )
            ),
            1e-10,
        )
        if a * b * c / (4 * area) < 1 / alpha:
            edges.update([(ia, ib), (ib, ic), (ic, ia)])
    lines = [(tuple(points[i]), tuple(points[j])) for i, j in edges]
    return unary_union(list(polygonize(lines)))


def fingerprint(path):
    stat = path.stat()
    result = {
        "path": str(path),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }
    if stat.st_size < 20_000_000:
        result["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    return result


def clean_axes(ax):
    ax.set_axis_off()
    ax.set_frame_on(False)
    ax.patch.set_alpha(0)
    for spine in ax.spines.values():
        spine.set_visible(False)


def save_figure(fig, out, stem):
    fig.patch.set_alpha(0)
    for extension in ["pdf", "svg", "png"]:
        fig.savefig(
            out / "plot" / f"{stem}.{extension}",
            transparent=True,
            facecolor="none",
            edgecolor="none",
            dpi=300,
            bbox_inches="tight",
            pad_inches=0.08,
        )
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    out = args.output
    for folder in ["plot", "data"]:
        (out / folder).mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "font.family": "Arial",
            "font.size": 14,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    cache_keys = [
        "update_nodeid_to_coords",
        "group_data_new",
        "group_color",
        "all_paths",
        "milestone_to_celltype",
    ]
    cache = {key: load_pickle(key) for key in cache_keys}
    nodes = cache["update_nodeid_to_coords"]
    groups = cache["group_data_new"]

    # Load the exact existing MB selection and display coordinates.
    raw = pd.read_csv(MAP_DIR / "query_umap_array.csv")
    named = pd.read_csv(
        MAP_DIR / "query_umap_array_cellnames.csv", index_col=0
    )
    tumor_type = pd.read_csv(MAP_DIR / "tumor_type.csv").iloc[:, 0]
    saved = pd.read_csv(CELL_CSV, index_col=0)
    assert len(saved) == EXPECTED_MB_CELLS and saved.index.is_unique
    assert named.index.is_unique and len(raw) == len(named) == len(tumor_type)
    np.testing.assert_array_equal(raw.to_numpy(), named.to_numpy())
    assert tumor_type.loc[saved.index].eq("MB").all()
    assert np.isfinite(saved[["UMAP_1", "UMAP_2"]].to_numpy()).all()

    # Reconstruct the original MB coordinate system without moving any MB dot.
    center_points = np.vstack(
        [list(nodes.values()), *[xy for xy, _ in groups.values()], raw.to_numpy()]
    )
    mb_rotation_center = np.array(
        [np.mean(center_points[:, 0]), np.mean(center_points[:, 1])]
    )
    reconstructed = rotate(raw.loc[saved.index].to_numpy(), mb_rotation_center)
    coordinate_error = float(
        np.abs(
            reconstructed - saved[["UMAP_1", "UMAP_2"]].to_numpy()
        ).max()
    )
    assert coordinate_error < 1e-10

    selected_names = named.index.take(saved.index.to_numpy())
    with h5py.File(MB_H5AD, "r") as handle:
        obs = handle["obs"]
        mb_names = pd.Index(read_h5_column(obs[obs.attrs["_index"]]))
        metadata = pd.DataFrame(
            {
                key: read_h5_column(obs[key])
                for key in ["celltype", "subgroup"]
            },
            index=mb_names,
        )
    assert set(mb_names).issubset(set(named.index[tumor_type.eq("MB").to_numpy()]))
    assert selected_names.isin(mb_names).all()

    exported = saved.copy()
    exported.index.name = "query_row"
    exported.insert(0, "cell_id", selected_names)
    exported["celltype"] = metadata.loc[selected_names, "celltype"].to_numpy()
    exported["subgroup"] = metadata.loc[selected_names, "subgroup"].to_numpy()
    exported.to_csv(out / "data" / "mb_projection_plotted_cells.csv")

    # Draw the pHGG/pLGG v8 reference framework in the unchanged MB coordinate system.
    rotated_nodes = {
        node: rotate(xy, mb_rotation_center) for node, xy in nodes.items()
    }
    rotated_groups = {
        group: rotate(xy, mb_rotation_center)
        for group, (xy, _) in groups.items()
    }
    label_shift = rotation_frame_translation(
        PHGG_ROTATION_CENTER, mb_rotation_center
    )

    # Verify that the two rotated frames differ only by the recorded translation.
    test_points = np.asarray(list(nodes.values()))
    frame_translation_error = float(
        np.abs(
            rotate(test_points, PHGG_ROTATION_CENTER)
            + label_shift
            - rotate(test_points, mb_rotation_center)
        ).max()
    )
    assert frame_translation_error < 1e-12

    fig, ax = plt.subplots(figsize=(14, 10), facecolor="none")
    for _, _, path in cache["all_paths"]:
        if path is None:
            continue
        vertices = np.array([rotated_nodes[node] for node in path])
        ax.plot(
            *vertices.T,
            color="brown",
            linewidth=REFERENCE_PATH_LINEWIDTH,
            alpha=REFERENCE_PATH_ALPHA,
            zorder=1,
        )

    boundary_colors = {**cache["group_color"], **BOUNDARY_COLOR_OVERRIDES}
    boundary_records = []
    for group_name, points in rotated_groups.items():
        shape = alpha_shape(points)
        if shape.is_empty:
            continue
        polygons = (
            [shape] if shape.geom_type == "Polygon" else list(shape.geoms)
        )
        boundary_records.append(
            {
                "clade_id": group_name,
                "alpha": CLADE_ALPHA,
                "color": to_hex(
                    boundary_colors.get(group_name, "gray")
                ),
                "polygon_count": len(polygons),
                "area": float(shape.area),
                "closed": all(
                    polygon.exterior.is_ring for polygon in polygons
                ),
            }
        )
        for polygon in polygons:
            ax.plot(
                *polygon.exterior.xy,
                color=boundary_colors.get(group_name, "gray"),
                linewidth=CLADE_BOUNDARY_LINEWIDTH,
                alpha=CLADE_BOUNDARY_ALPHA,
                zorder=2,
            )

    # Unchanged MB cell rendering and exact saved coordinates.
    scatter = ax.scatter(
        saved.UMAP_1,
        saved.UMAP_2,
        c=MB_COLOR,
        s=MB_CELL_SIZE,
        alpha=MB_CELL_ALPHA,
        edgecolors="none",
        rasterized=False,
        zorder=3,
    )
    np.testing.assert_array_equal(
        np.asarray(scatter.get_offsets()),
        saved[["UMAP_1", "UMAP_2"]].to_numpy(),
    )

    label_records = []
    for annotation_id, label, phgg_position, color in PHGG_FRAME_LABELS:
        group, _, branch_celltype = annotation_id.partition(":")
        members = set(groups[group][1])
        if branch_celltype:
            members = {
                node
                for node in members
                if cache["milestone_to_celltype"].get(node)
                == branch_celltype
            }
            assert members
        counts = Counter(
            str(cache["milestone_to_celltype"].get(node, "unannotated"))
            for node in members
        )
        position = np.asarray(phgg_position, dtype=float) + label_shift
        label_records.append(
            {
                "annotation_id": annotation_id,
                "clade_id": group,
                "branch_celltype": branch_celltype,
                "label": label,
                "phgg_source_x": phgg_position[0],
                "phgg_source_y": phgg_position[1],
                "display_x": float(position[0]),
                "display_y": float(position[1]),
                "color": color,
                "font_size_pt": LABEL_FONT_SIZE,
                "font_family": "Arial",
                "font_weight": "bold",
                "member_count": len(members),
                "membership_source": "group_data_new.pkl",
                "milestone_celltype_counts": json.dumps(
                    dict(sorted(counts.items()))
                ),
            }
        )
        ax.text(
            *position,
            label,
            fontsize=LABEL_FONT_SIZE,
            fontweight="bold",
            color=color,
            ha="center",
            va="center",
            zorder=4,
            clip_on=False,
        )

    pd.DataFrame(label_records).to_csv(
        out / "data" / "projection_clade_labels.csv", index=False
    )
    pd.DataFrame(boundary_records).to_csv(
        out / "data" / "projection_clade_boundaries.csv", index=False
    )

    # Match pHGG/pLGG v8: no title and no tumor legend.
    ax.margins(x=0.04, y=0.04)
    clean_axes(ax)
    fig.tight_layout(pad=0.5)
    output_stem = "MB_projection_phgg_style_clademap_bold_transparent"
    save_figure(fig, out, output_stem)

    inputs = [
        CELL_CSV,
        MB_H5AD,
        PROJECT / "create_mb_in_clade_coords.py",
        MB_SOURCE_SCRIPT,
        PHGG_STYLE_SOURCE,
        *[MAP_DIR / f"{key}.pkl" for key in cache_keys],
        MAP_DIR / "query_umap_array.csv",
        MAP_DIR / "query_umap_array_cellnames.csv",
        MAP_DIR / "tumor_type.csv",
    ]
    audit = {
        "cell_count": len(saved),
        "all_projected_MB_cells": len(mb_names),
        "cell_selection": (
            "Existing mb_in_clade_coords.csv rows; no new filtering"
        ),
        "tumor_projection_unchanged": {
            "coordinates_identical_to_saved_csv": True,
            "color": MB_COLOR,
            "point_size": MB_CELL_SIZE,
            "point_alpha": MB_CELL_ALPHA,
            "rasterized": False,
        },
        "rotation": {
            "degrees": 45,
            "mb_rotation_center": mb_rotation_center.tolist(),
            "phgg_style_source_center": PHGG_ROTATION_CENTER.tolist(),
            "phgg_to_mb_display_translation": label_shift.tolist(),
            "coordinate_reconstruction_max_error": coordinate_error,
            "frame_translation_max_error": frame_translation_error,
        },
        "clademap_style": {
            "source_script": str(PHGG_STYLE_SOURCE),
            "clade_alpha": CLADE_ALPHA,
            "reference_path_linewidth": REFERENCE_PATH_LINEWIDTH,
            "reference_path_alpha": REFERENCE_PATH_ALPHA,
            "boundary_linewidth": CLADE_BOUNDARY_LINEWIDTH,
            "boundary_alpha": CLADE_BOUNDARY_ALPHA,
            "boundary_color_overrides": BOUNDARY_COLOR_OVERRIDES,
            "label_font": "Arial Bold",
            "label_font_size_pt": LABEL_FONT_SIZE,
            "title": False,
            "legend": False,
            "transparent_background": True,
            "figure_inches": [14, 10],
        },
        "annotation_count": len(label_records),
        "labels": label_records,
        "formats": ["pdf", "svg", "png"],
        "png_dpi": 300,
        "inputs": [fingerprint(path) for path in inputs],
        "versions": {
            "python": sys.version,
            "numpy": np.__version__,
            "matplotlib": matplotlib.__version__,
        },
    }
    (out / "analysis_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n"
    )
    print(
        f"Prepared {len(saved):,} unchanged MB cells with the pHGG/pLGG v8 "
        "CladeMap frame."
    )
    print("Saved:", out)


if __name__ == "__main__":
    main()
