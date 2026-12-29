#!/usr/bin/env python3
# Updated reproducible copy of: /home4/lx/pbt_development_origin/glioma_origin/phgg_plgg_compare/phgg_plgg_umap_plot_1/a_gliomas_clademap/plot_gliomas_clademap_mb_style.py
# Canonical public label: Astrocyte; historical internal topology keys are retained.
"""Plot final pHGG/pLGG tumor cells as a hybrid vector CladeMap.

Only the dense tumor-cell layer is rasterized at 900 dpi. Reference paths,
clade boundaries, and public labels remain editable vector objects in PDF and
SVG. The two discrete tumor subgroups are drawn in a fixed random interleaving
so neither subgroup systematically covers the other in dense regions.
"""

from __future__ import annotations

import hashlib
import h5py
import json
import os
import pickle
from collections import Counter
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_phgg_plgg_clademap_hybrid_vector")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import to_hex
import numpy as np
import pandas as pd
from scipy.spatial import Delaunay
from shapely.geometry import MultiPoint, Point
from shapely.ops import polygonize, unary_union


SOURCE_BASE = Path(
    "/home4/lx/pbt_development_origin/glioma_origin/phgg_plgg_compare/"
    "phgg_plgg_umap_plot_1/a_gliomas_clademap"
)
MODULE_DIR = Path(__file__).resolve().parents[1]
BASE = MODULE_DIR / "results/figures/phgg_plgg_clademap_hybrid_vector"
DATA = BASE / "data"
PLOT = BASE / "plot"
DATA.mkdir(parents=True, exist_ok=True)
PLOT.mkdir(parents=True, exist_ok=True)

MAP_DIR = Path("/home4/lx/all_wt_data/stavia/mapping_plot_data")
FINAL_H5ADS = {
    "Phgg": Path(
        "/home4/lx/pbt_development_origin/glioma_origin/phgg_origin/infercnv/"
        "recaculate_infercnv/data/Phgg_final_tumor_adata.h5ad"
    ),
    "Plgg": Path(
        "/home4/lx/pbt_development_origin/glioma_origin/plgg_origin/infer_cnv/"
        "recaculate_infercnv/data/Plgg_final_tumor_adata.h5ad"
    ),
}
EXPECTED_COUNTS = {"Phgg": 17_490, "Plgg": 13_273}
EXPECTED_GLOBAL_CENTER = np.array([10.957497122425343, 0.9683394711475891])
COLORS = {"Phgg": "#284caf", "Plgg": "#E78A11"}

# Exactly match the finalized MB CladeMap visual settings.
CLADE_ALPHA = 0.05
REFERENCE_PATH_LINEWIDTH = 1.8
REFERENCE_PATH_ALPHA = 0.62
CLADE_BOUNDARY_LINEWIDTH = 3.0
CLADE_BOUNDARY_ALPHA = 0.95
PROJECTED_CELL_SIZE = 2.6
PROJECTED_CELL_ALPHA = 0.85
EXPORT_DPI = 900
DRAW_ORDER_SEED = 43
LABEL_FONT_SIZE = 30
ODC1_COLOR = "#A68A00"
BOUNDARY_COLOR_OVERRIDES = {"G9": ODC1_COLOR}

PROJECTION_LABELS = [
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

# The hand-tuned label positions above were defined in the former glioma
# frame. Equal-angle rotations about different centers differ by one constant
# translation, so shift these labels into the shared MB/GGM frame at run time.
SOURCE_LABEL_ROTATION_CENTER = np.array(
    [8.901249914847824, 1.381738068843968]
)


def load_pickle(name: str):
    with (MAP_DIR / f"{name}.pkl").open("rb") as handle:
        return pickle.load(handle)


def fingerprint(path: Path) -> dict:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    try:
        display_path = str(path.relative_to(BASE))
    except ValueError:
        display_path = str(path)
    return {
        "path": display_path,
        "size_bytes": path.stat().st_size,
        "sha256": digest.hexdigest(),
    }


def rotate(points, center):
    angle = np.deg2rad(45)
    rotation = np.array(
        [[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]]
    )
    return (np.asarray(points) - center) @ rotation.T + center


def rotation_frame_translation(source_center, target_center):
    """Return the constant shift between equal-angle rotated frames."""
    angle = np.deg2rad(45)
    rotation = np.array(
        [[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]]
    )
    source_offset = source_center - source_center @ rotation.T
    target_offset = target_center - target_center @ rotation.T
    return target_offset - source_offset


def read_final_cell_ids_and_umap(path: Path):
    """Read cell IDs and the unrotated projection UMAP without loading X."""
    with h5py.File(path, "r") as handle:
        obs = handle["obs"]
        cell_ids = pd.Index(obs[obs.attrs["_index"]].asstr()[:], name="cell_id")
        umap = np.asarray(handle["obsm"]["X_umap"][:], dtype=float)
    if cell_ids.has_duplicates:
        raise ValueError(f"Duplicated cell IDs in {path}")
    if umap.shape != (len(cell_ids), 2):
        raise ValueError(f"Unexpected X_umap shape in {path}: {umap.shape}")
    return cell_ids, umap


def alpha_shape(points, alpha=CLADE_ALPHA):
    points = np.asarray(points)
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
    segments = [(tuple(points[i]), tuple(points[j])) for i, j in edges]
    return unary_union(list(polygonize(segments)))


def clean_axes(ax):
    ax.set_axis_off()
    ax.set_frame_on(False)
    ax.patch.set_alpha(0)
    for spine in ax.spines.values():
        spine.set_visible(False)


def save_figure(fig, stem: str):
    fig.patch.set_alpha(0)
    for extension in ("pdf", "svg", "png"):
        fig.savefig(
            PLOT / f"{stem}.{extension}",
            transparent=True,
            facecolor="none",
            edgecolor="none",
            dpi=EXPORT_DPI,
            bbox_inches="tight",
            pad_inches=0.08,
        )
    plt.close(fig)


def main():
    font_dir = Path("/home/lx/.local/share/fonts/Arial")
    for font_file in sorted(font_dir.glob("Arial*.ttf")):
        font_manager.fontManager.addfont(font_file)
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

    nodes = load_pickle("update_nodeid_to_coords")
    groups = load_pickle("group_data_new")
    group_colors = load_pickle("group_color")
    all_paths = load_pickle("all_paths")
    milestone_celltypes = load_pickle("milestone_to_celltype")

    # Use the same complete mapping inputs as MB and GGM to define one fixed
    # global rotation center. The pHGG/pLGG selection never enters this mean.
    raw = pd.read_csv(MAP_DIR / "query_umap_array.csv")
    named = pd.read_csv(
        MAP_DIR / "query_umap_array_cellnames.csv", index_col=0
    )
    tumor_type = pd.read_csv(MAP_DIR / "tumor_type.csv").iloc[:, 0]
    tumor_type.index = named.index
    if not named.index.is_unique:
        raise ValueError("Global query cell IDs are not unique")
    if not (len(raw) == len(named) == len(tumor_type)):
        raise ValueError("Global query coordinate tables have unequal lengths")
    np.testing.assert_array_equal(raw.to_numpy(), named.to_numpy())

    center_points = np.vstack(
        [
            np.asarray(list(nodes.values())),
            *[points for points, _ in groups.values()],
            raw.to_numpy(),
        ]
    )
    # Keep the calculation expression identical to the MB/GGM scripts.  This
    # also avoids a harmless ~1e-14 rounding difference from mean(axis=0).
    rotation_center = np.array(
        [np.mean(center_points[:, 0]), np.mean(center_points[:, 1])]
    )
    np.testing.assert_allclose(
        rotation_center, EXPECTED_GLOBAL_CENTER, rtol=0, atol=1e-12
    )

    # Select the new final tumor cells by ID, but obtain their coordinates
    # from the original global projection table. X_umap in both final h5ad
    # files is retained only as an independent coordinate validation.
    cell_frames = []
    coordinate_errors = {}
    for batch, h5ad_path in FINAL_H5ADS.items():
        cell_ids, h5ad_umap = read_final_cell_ids_and_umap(h5ad_path)
        missing = cell_ids.difference(named.index)
        if len(missing):
            raise ValueError(
                f"{batch}: {len(missing)} final cells are absent from the global projection"
            )
        if not tumor_type.loc[cell_ids].eq(batch).all():
            raise ValueError(f"{batch}: tumor_type does not match the final h5ad")
        projection_umap = named.loc[cell_ids].to_numpy(dtype=float)
        coordinate_errors[batch] = float(
            np.abs(projection_umap - h5ad_umap).max()
        )
        if coordinate_errors[batch] >= 2e-6:
            raise ValueError(
                f"{batch}: h5ad X_umap does not match global projection coordinates "
                f"(max error {coordinate_errors[batch]})"
            )
        frame = pd.DataFrame(
            projection_umap,
            index=cell_ids,
            columns=["UMAP_1", "UMAP_2"],
        )
        frame["batch"] = batch
        cell_frames.append(frame)

    cells = pd.concat(cell_frames, axis=0)
    if cells.index.has_duplicates:
        raise ValueError("pHGG and pLGG final cell IDs overlap")
    subgroup_counts = cells["batch"].value_counts().to_dict()
    if subgroup_counts != EXPECTED_COUNTS:
        raise ValueError(f"Unexpected subgroup counts: {subgroup_counts}")

    plotted_coordinates = rotate(
        cells[["UMAP_1", "UMAP_2"]].to_numpy(), rotation_center
    )
    cells[["display_x", "display_y"]] = plotted_coordinates

    rotated_nodes = {
        node: rotate(coordinate, rotation_center)
        for node, coordinate in nodes.items()
    }
    rotated_groups = {
        group: rotate(points, rotation_center)
        for group, (points, _) in groups.items()
    }

    # Match create_mb_in_clade_coords.py exactly: construct the alpha-shape
    # for every group_data_new clade and retain a tumor cell when its point
    # intersects at least one clade polygon. Keep all overlapping clade IDs.
    clade_shapes = {
        group_name: alpha_shape(points, CLADE_ALPHA)
        for group_name, points in rotated_groups.items()
    }
    clade_labels = []
    for x, y in plotted_coordinates:
        point = Point(x, y)
        memberships = [
            str(group_name)
            for group_name, shape in clade_shapes.items()
            if not shape.is_empty and shape.intersects(point)
        ]
        clade_labels.append(";".join(memberships) if memberships else "Unassigned")
    cells["Clade_Label"] = clade_labels

    prefilter_counts = cells["batch"].value_counts().to_dict()
    inside_mask = cells["Clade_Label"].ne("Unassigned")
    outside_counts = cells.loc[~inside_mask, "batch"].value_counts().to_dict()
    cells = cells.loc[inside_mask].copy()
    plotted_coordinates = cells[["display_x", "display_y"]].to_numpy()
    plotted_counts = cells["batch"].value_counts().to_dict()
    cells.to_csv(
        DATA / "final_gliomas_in_clade_projection_cells_global_center_hybrid_vector.csv",
        index_label="cell_id",
    )

    label_shift = rotation_frame_translation(
        SOURCE_LABEL_ROTATION_CENTER, rotation_center
    )

    fig, ax = plt.subplots(figsize=(14, 10), facecolor="none")
    for _, _, path in all_paths:
        if path is None:
            continue
        vertices = np.asarray([rotated_nodes[node] for node in path])
        ax.plot(
            *vertices.T,
            color="brown",
            linewidth=REFERENCE_PATH_LINEWIDTH,
            alpha=REFERENCE_PATH_ALPHA,
            zorder=1,
        )

    boundary_colors = {**group_colors, **BOUNDARY_COLOR_OVERRIDES}
    boundary_records = []
    for group_name, points in rotated_groups.items():
        shape = alpha_shape(points)
        if shape.is_empty:
            continue
        polygons = [shape] if shape.geom_type == "Polygon" else list(shape.geoms)
        boundary_records.append(
            {
                "clade_id": group_name,
                "alpha": CLADE_ALPHA,
                "color": to_hex(boundary_colors.get(group_name, "gray")),
                "polygon_count": len(polygons),
                "area": float(shape.area),
                "closed": all(polygon.exterior.is_ring for polygon in polygons),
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

    draw_rng = np.random.default_rng(DRAW_ORDER_SEED)
    draw_order = draw_rng.permutation(len(cells))
    draw_cells = cells.iloc[draw_order]
    ax.scatter(
        draw_cells["display_x"],
        draw_cells["display_y"],
        c=draw_cells["batch"].map(COLORS).tolist(),
        s=PROJECTED_CELL_SIZE,
        alpha=PROJECTED_CELL_ALPHA,
        edgecolors="none",
        rasterized=True,
        zorder=3,
    )

    label_records = []
    for annotation_id, label, source_position, color in PROJECTION_LABELS:
        position = np.asarray(source_position, dtype=float) + label_shift
        group, _, branch_celltype = annotation_id.partition(":")
        members = set(groups[group][1])
        if branch_celltype:
            members = {
                node
                for node in members
                if milestone_celltypes.get(node) == branch_celltype
            }
            if not members:
                raise ValueError(f"No original milestones match {annotation_id}")
        counts = Counter(
            str(milestone_celltypes.get(node, "unannotated")) for node in members
        )
        label_records.append(
            {
                "annotation_id": annotation_id,
                "clade_id": group,
                "branch_celltype": branch_celltype,
                "label": label,
                "source_display_x": source_position[0],
                "source_display_y": source_position[1],
                "display_x": float(position[0]),
                "display_y": float(position[1]),
                "color": color,
                "font_size_pt": LABEL_FONT_SIZE,
                "font_family": "Arial",
                "font_weight": "bold",
                "member_count": len(members),
                "milestone_celltype_counts": json.dumps(dict(sorted(counts.items()))),
            }
        )
        ax.text(
            *position,
            label,
            fontsize=LABEL_FONT_SIZE,
            fontfamily="Arial",
            fontweight="bold",
            color=color,
            ha="center",
            va="center",
            zorder=4,
            clip_on=False,
        )

    pd.DataFrame(label_records).to_csv(
        DATA / "final_projection_clade_labels_global_center_hybrid_vector.csv",
        index=False,
    )
    pd.DataFrame(boundary_records).to_csv(
        DATA / "final_projection_clade_boundaries_global_center_hybrid_vector.csv",
        index=False,
    )

    # Match MB: no title, no legend, identical margins and layout padding.
    ax.margins(x=0.04, y=0.04)
    clean_axes(ax)
    fig.tight_layout(pad=0.5)
    stem = "pHGG_pLGG_clademap_hybrid_vector"
    save_figure(fig, stem)

    input_files = [
        *FINAL_H5ADS.values(),
        MAP_DIR / "query_umap_array.csv",
        MAP_DIR / "query_umap_array_cellnames.csv",
        MAP_DIR / "tumor_type.csv",
        *[
            MAP_DIR / f"{name}.pkl"
            for name in (
                "update_nodeid_to_coords",
                "group_data_new",
                "group_color",
                "all_paths",
                "milestone_to_celltype",
            )
        ],
    ]
    audit = {
        "status": "complete",
        "purpose": (
            "Plot final pHGG/pLGG tumor cells that intersect a CladeMap "
            "alpha-shape, using the same complete-query 45-degree rotation "
            "center and spatial filtering strategy as MB/GGM."
        ),
        "cell_count": int(len(cells)),
        "final_h5ad_cell_counts_before_clade_filter": prefilter_counts,
        "subgroup_counts": plotted_counts,
        "outside_clade_counts": outside_counts,
        "subgroup_colors": COLORS,
        "h5ad_vs_global_projection_max_error": coordinate_errors,
        "global_query_cell_count_used_for_center": int(len(raw)),
        "center_components": [
            "update_nodeid_to_coords",
            "group_data_new",
            "complete query_umap_array.csv",
        ],
        "clade_filter": {
            "method": "alpha-shape point intersection",
            "source": "group_data_new.pkl",
            "alpha": CLADE_ALPHA,
            "keep_rule": "intersects at least one clade polygon",
            "multi_clade_labels_retained": True,
        },
        "rotation_degrees": 45,
        "rotation_center": rotation_center.tolist(),
        "matches_mb_ggm_global_center": True,
        "source_label_rotation_center": SOURCE_LABEL_ROTATION_CENTER.tolist(),
        "label_frame_translation": label_shift.tolist(),
        "style": {
            "clade_alpha": CLADE_ALPHA,
            "reference_path_linewidth": REFERENCE_PATH_LINEWIDTH,
            "reference_path_alpha": REFERENCE_PATH_ALPHA,
            "clade_boundary_linewidth": CLADE_BOUNDARY_LINEWIDTH,
            "clade_boundary_alpha": CLADE_BOUNDARY_ALPHA,
            "projected_cell_size": PROJECTED_CELL_SIZE,
            "projected_cell_alpha": PROJECTED_CELL_ALPHA,
            "previous_projected_cell_alpha": 0.62,
            "cell_draw_order": (
                "deterministic random interleaving across tumor subgroups"
            ),
            "cell_draw_order_seed": DRAW_ORDER_SEED,
            "cell_point_layer_rasterized": True,
            "raster_layer_dpi": EXPORT_DPI,
            "vector_layers": [
                "reference paths",
                "clade boundaries",
                "clade labels",
            ],
            "font_family": "Arial",
            "global_font_size_pt": 14,
            "label_font_family": "Arial Bold",
            "label_font_size_pt": LABEL_FONT_SIZE,
            "figure_inches": [14, 10],
            "title": False,
            "legend": False,
            "axes": False,
            "transparent_background": True,
            "margins": [0.04, 0.04],
            "tight_layout_pad": 0.5,
            "save_pad_inches": 0.08,
            "png_dpi": EXPORT_DPI,
        },
        "label_count": len(label_records),
        "labels": label_records,
        "outputs": [
            f"plot/{stem}.pdf",
            f"plot/{stem}.svg",
            f"plot/{stem}.png",
            "data/final_gliomas_in_clade_projection_cells_global_center_hybrid_vector.csv",
            "data/final_projection_clade_labels_global_center_hybrid_vector.csv",
            "data/final_projection_clade_boundaries_global_center_hybrid_vector.csv",
        ],
        "inputs": [fingerprint(path) for path in input_files],
    }
    (BASE / "pHGG_pLGG_clademap_hybrid_vector_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n"
    )

    print(f"Final h5ad cells before clade filter: {sum(prefilter_counts.values()):,} ({prefilter_counts})")
    print(f"Cells inside CladeMap: {len(cells):,} ({plotted_counts})")
    print(f"Cells outside CladeMap: {sum(outside_counts.values()):,} ({outside_counts})")
    print(f"Shared MB/GGM rotation center: {rotation_center.tolist()}")
    print(f"h5ad/global-coordinate errors: {coordinate_errors}")
    print(f"Saved shared-frame glioma CladeMap to: {PLOT}")


if __name__ == "__main__":
    main()
