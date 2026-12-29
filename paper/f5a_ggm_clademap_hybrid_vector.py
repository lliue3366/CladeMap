#!/usr/bin/env python3
# Updated reproducible copy of: /home4/lx/pbt_development_origin/ganglioglioma_origin/ggm_projection/a_clademap_bold/plot_ggm_projection.py
# Canonical public label: Astrocyte; historical internal topology keys are retained.
"""Draw the existing 22,517-cell GGM projection as a hybrid vector figure.

The existing GGM cell selection, saved display coordinates, and green tumor
color are retained. The CladeMap frame follows the pHGG/pLGG v8 settings. Only
the dense projected-cell layer is rasterized at 900 dpi; reference paths,
clade boundaries, and labels remain editable vector objects in PDF and SVG.
"""

import os

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_ggm_clademap_hybrid_vector")

import argparse
from collections import Counter
import hashlib
import json
import pickle
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex
import numpy as np
import pandas as pd
import scipy
import shapely
from scipy.spatial import Delaunay
from shapely.geometry import MultiPoint
from shapely.ops import polygonize, unary_union


PROJECT = Path(
    "/home4/lx/pbt_development_origin/ganglioglioma_origin/ggm_projection"
)
MODULE_DIR = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = MODULE_DIR / "results/figures/ggm_clademap_hybrid_vector"
MAP_DIR = Path("/home4/lx/all_wt_data/stavia/mapping_plot_data")
SOURCE_DIR = Path(
    "/home4/lx/all_wt_data/stavia/tumor_projection_to_clademap/ggm"
)
CELL_TABLE = (
    SOURCE_DIR
    / "df_neoplastic_ggm_reference_tree_transition_projection_labeled.csv"
)
CELL_OBJECT = Path(
    "/home4/lx/pbt_development_origin/ganglioglioma_origin/"
    "GGM_annotation/neoplastic_ggm_adata_1.h5ad"
)
SOURCE_NOTEBOOK = (
    SOURCE_DIR / "ggm_branch_identity_intermediate_annotation.ipynb"
)
PHGG_STYLE_SOURCE = Path(
    "/home4/lx/pbt_development_origin/glioma_origin/phgg_plgg_compare/"
    "phgg_plgg_umap_plot_1/plot_phgg_plgg_projection_bold_v8.py"
)

EXPECTED_GGM_CELLS = 22_517
TUMOR_COLOR = "#2ca02c"
TUMOR_CELL_SIZE = 2.6
TUMOR_CELL_ALPHA = 0.85
EXPORT_DPI = 900

# pHGG/pLGG v8 CladeMap settings.
CLADE_ALPHA = 0.05
REFERENCE_PATH_LINEWIDTH = 1.8
REFERENCE_PATH_ALPHA = 0.62
CLADE_BOUNDARY_LINEWIDTH = 3.0
CLADE_BOUNDARY_ALPHA = 0.95
LABEL_FONT_SIZE = 28
ODC1_COLOR = "#A68A00"
BOUNDARY_COLOR_OVERRIDES = {"G9": ODC1_COLOR}

# Coordinates from the final pHGG/pLGG v8 figure. They are translated into
# the unchanged GGM display coordinate system at run time.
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


def rotate(points, center):
    """Apply the source notebook's 45-degree display transformation."""
    points = np.asarray(points, dtype=float)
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
    """Return the constant shift between equal-angle rotated frames."""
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


def fingerprint(path, hash_content=True):
    stat = path.stat()
    result = {
        "path": str(path),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }
    if hash_content and stat.st_size < 20_000_000:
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
            dpi=EXPORT_DPI,
            bbox_inches="tight",
            pad_inches=0.08,
        )
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    out = args.output_dir
    for folder in ["plot", "data"]:
        (out / folder).mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "font.family": "Arial",
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    cache_names = [
        "update_nodeid_to_coords",
        "group_data_new",
        "group_color",
        "all_paths",
        "milestone_to_celltype",
    ]
    cache = {name: load_pickle(name) for name in cache_names}
    nodes = cache["update_nodeid_to_coords"]
    groups = cache["group_data_new"]

    raw = pd.read_csv(MAP_DIR / "query_umap_array.csv")
    named = pd.read_csv(
        MAP_DIR / "query_umap_array_cellnames.csv", index_col=0
    )
    tumor_type = pd.read_csv(MAP_DIR / "tumor_type.csv").iloc[:, 0]
    saved = pd.read_csv(CELL_TABLE, index_col=0)
    saved.index = saved.index.astype(str)
    assert len(saved) == EXPECTED_GGM_CELLS and saved.index.is_unique
    assert named.index.is_unique and len(raw) == len(named) == len(tumor_type)
    np.testing.assert_array_equal(raw.to_numpy(), named.to_numpy())

    with h5py.File(CELL_OBJECT, "r") as handle:
        obs = handle["obs"]
        names = pd.Index(obs[obs.attrs["_index"]].asstr()[:])
    np.testing.assert_array_equal(saved.index.to_numpy(), names.to_numpy())
    row_indices = named.index.get_indexer(saved.index)
    assert (row_indices >= 0).all()
    assert tumor_type.iloc[row_indices].eq("GGM").all()

    # Recreate the source rotation only to validate the saved GGM coordinates.
    center_points = np.vstack(
        [list(nodes.values()), *[xy for xy, _ in groups.values()], raw.to_numpy()]
    )
    ggm_rotation_center = np.array(
        [np.mean(center_points[:, 0]), np.mean(center_points[:, 1])]
    )
    plotted_xy = saved[["UMAP_1", "UMAP_2"]].to_numpy()
    reconstructed = rotate(raw.iloc[row_indices].to_numpy(), ggm_rotation_center)
    coordinate_error = float(np.abs(reconstructed - plotted_xy).max())
    assert coordinate_error < 1e-10
    assert np.isfinite(plotted_xy).all()

    saved[["UMAP_1", "UMAP_2", "Clade_Label", "Final_Label"]].to_csv(
        out / "data" / "GGM_projection_plotted_cells_hybrid_vector.csv",
        index_label="cell_id",
    )

    rotated_nodes = {
        node: rotate(xy, ggm_rotation_center) for node, xy in nodes.items()
    }
    rotated_groups = {
        group: rotate(xy, ggm_rotation_center)
        for group, (xy, _) in groups.items()
    }
    label_shift = rotation_frame_translation(
        PHGG_ROTATION_CENTER, ggm_rotation_center
    )
    test_points = np.asarray(list(nodes.values()))
    frame_translation_error = float(
        np.abs(
            rotate(test_points, PHGG_ROTATION_CENTER)
            + label_shift
            - rotate(test_points, ggm_rotation_center)
        ).max()
    )
    assert frame_translation_error < 1e-12

    fig, ax = plt.subplots(figsize=(14, 10), facecolor="none")
    path_count = 0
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
        path_count += 1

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

    scatter = ax.scatter(
        *plotted_xy.T,
        color=TUMOR_COLOR,
        s=TUMOR_CELL_SIZE,
        alpha=TUMOR_CELL_ALPHA,
        edgecolors="none",
        linewidths=0,
        rasterized=True,
        zorder=3,
    )
    np.testing.assert_array_equal(np.asarray(scatter.get_offsets()), plotted_xy)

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
            color=color,
            ha="center",
            va="center",
            fontsize=LABEL_FONT_SIZE,
            fontweight="bold",
            clip_on=False,
            zorder=4,
        )

    pd.DataFrame(label_records).to_csv(
        out / "data" / "GGM_projection_labels_hybrid_vector.csv", index=False
    )
    pd.DataFrame(boundary_records).to_csv(
        out / "data" / "GGM_projection_clade_boundaries_hybrid_vector.csv",
        index=False,
    )

    # Match the pHGG/pLGG v8 frame: no title and no tumor legend.
    ax.margins(x=0.04, y=0.04)
    clean_axes(ax)
    fig.tight_layout(pad=0.5)
    stem = "GGM_projection_clademap_hybrid_vector"
    save_figure(fig, out, stem)

    inputs = [
        CELL_TABLE,
        SOURCE_NOTEBOOK,
        PHGG_STYLE_SOURCE,
        *[MAP_DIR / f"{name}.pkl" for name in cache_names],
        MAP_DIR / "query_umap_array.csv",
        MAP_DIR / "query_umap_array_cellnames.csv",
        MAP_DIR / "tumor_type.csv",
    ]
    audit = {
        "source_notebook": str(SOURCE_NOTEBOOK),
        "source_cell_zero_based": 1,
        "source_saved_execution_count": 10,
        "cell_count": len(saved),
        "inside_clade_cells": int((~saved.is_extra_clade).sum()),
        "extra_clade_cells": int(saved.is_extra_clade.sum()),
        "cohort": (
            "All 22,517 neoplastic GGM cells, including extra-clade cells"
        ),
        "cell_ids_match_neoplastic_h5ad_in_order": True,
        "scatter_coordinates_identical_to_source_csv": True,
        "new_projection_or_annotation_performed": False,
        "tumor_projection": {
            "color": TUMOR_COLOR,
            "point_size": TUMOR_CELL_SIZE,
            "point_alpha": TUMOR_CELL_ALPHA,
            "previous_point_alpha": 0.62,
            "rasterized": True,
            "raster_layer_dpi": EXPORT_DPI,
        },
        "rotation": {
            "degrees": 45,
            "ggm_rotation_center": ggm_rotation_center.tolist(),
            "phgg_style_source_center": PHGG_ROTATION_CENTER.tolist(),
            "phgg_to_ggm_display_translation": label_shift.tolist(),
            "coordinate_reconstruction_max_error": coordinate_error,
            "frame_translation_max_error": frame_translation_error,
        },
        "clademap_style": {
            "source_script": str(PHGG_STYLE_SOURCE),
            "clade_alpha": CLADE_ALPHA,
            "reference_path_count": path_count,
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
            "vector_layers": [
                "reference paths",
                "clade boundaries",
                "clade labels",
            ],
        },
        "labels": label_records,
        "software": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "matplotlib": matplotlib.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
        },
        "inputs": [fingerprint(path) for path in inputs]
        + [fingerprint(CELL_OBJECT, False)],
        "outputs": [
            f"plot/{stem}.{extension}" for extension in ("pdf", "svg", "png")
        ]
        + [
            "data/GGM_projection_plotted_cells_hybrid_vector.csv",
            "data/GGM_projection_labels_hybrid_vector.csv",
            "data/GGM_projection_clade_boundaries_hybrid_vector.csv",
        ],
    }
    (out / "GGM_projection_clademap_hybrid_vector_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n"
    )
    print(
        f"Saved {len(saved):,} unchanged GGM cells with the pHGG/pLGG v8 "
        f"CladeMap frame to {out}"
    )
    print(f"Coordinate reconstruction error: {coordinate_error:.3g}")


if __name__ == "__main__":
    main()
