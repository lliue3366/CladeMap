from collections import Counter, defaultdict

import numpy as np
import pandas as pd
import scanpy as sc
from shapely.geometry import Point

from .lineage import boundary, lineage_names


def project_query(ref, query):
    """Follow the historical ingest call on preprocessed AnnData objects."""
    genes = ref.var_names[ref.var["highly_variable"]].intersection(query.var_names)
    ref_subset = ref[:, genes].copy()
    mapped = query[:, genes].copy()
    for data in (ref_subset, mapped):
        if hasattr(data.X, "toarray"):
            data.X = data.X.toarray()
        data.X = data.X.astype("float32")
    sc.tl.ingest(mapped, ref_subset, obs="celltype")
    return mapped


def regions_at(xy, regions):
    """Report geometric matches separately from the transferred cell type."""
    point = Point(xy)
    return [key for key, polygon in regions.items() if polygon.contains(point)]


ALPHA = 0.05
MAIN_EDGE_QUANTILE = 0.75      # keep edges in the top 25% of all_path reuse frequency
DISTANCE_QUANTILE = 0.75       # keep the closest 75% of extra-clade-to-transition-branch projections
reference_edges = [
    ('neuroepithelial', 'Radial glia'),
    ('Radial glia', 'IPC'),
    ('IPC', 'GABA'),
    ('IPC', 'Gluta'),
    ('Radial glia', 'APC(Astrocyte)'),
    ('Radial glia', 'ODC1'),
    ('ODC1', 'ODC2'),
]
reference_edge_set = set(reference_edges)


def _rotate_frame(nodes, groups, query):
    """Use all projected cells for the original 45-degree rotation center."""
    xy = np.vstack([list(nodes.values()), *[v["coords"] for v in groups.values()],
                    query.to_numpy()])
    center = np.mean(xy[:, 0]), np.mean(xy[:, 1])
    theta = np.deg2rad(45)

    def rotate(x, y):
        u, v = x - center[0], y - center[1]
        return (u*np.cos(theta) - v*np.sin(theta) + center[0],
                u*np.sin(theta) + v*np.cos(theta) + center[1])

    graph = {n: rotate(*p) for n, p in nodes.items()}
    regions = {g: boundary([rotate(*p) for p in item["coords"]], ALPHA)
               for g, item in groups.items()}
    query = query.copy()
    query.iloc[:, 0], query.iloc[:, 1] = rotate(*query.to_numpy().T)
    return graph, regions, query


def _transition(lineages, i):
    """Only adjacent lineages may vote, oriented from parent to child."""
    if lineages[i] is not None and lineages[i] == lineages[i+1]:
        return None, "inside_same_lineage"
    left = next((v for v in reversed(lineages[:i+1]) if v is not None), None)
    right = next((v for v in lineages[i+1:] if v is not None), None)
    if left is None or right is None:
        return None, "missing_flanking_lineage"
    if left == right:
        return None, "same_flanking_lineage"
    for pair in [(left, right), (right, left)]:
        if pair in reference_edge_set:
            return pair, "reference_tree_transition"
    return None, "not_adjacent_in_reference_tree"


def transition_edges(paths, labels, nodes, regions, names):
    """Count undirected edge reuse and vote along the original ordered paths."""
    def lineage(n):
        if n in labels:
            group = f"G{labels[n]}"
            return names.get(group, group)
        if n in nodes:
            point = Point(nodes[n])
            hits = [g for g, shape in regions.items() if shape.intersects(point)]
            if hits:
                return names[min(hits, key=lambda g: regions[g].distance(point))]
        return None

    counts = Counter()
    path_ids = defaultdict(set)
    votes = defaultdict(Counter)
    reasons = defaultdict(Counter)
    for idx, path in enumerate(paths.values()):
        lineages = [lineage(n) for n in path]
        for i, (a, b) in enumerate(zip(path, path[1:])):
            if a not in nodes or b not in nodes:
                continue
            edge = tuple(sorted((a, b)))
            counts[edge] += 1
            path_ids[edge].add(idx)
            pair, reason = _transition(lineages, i)
            reasons[edge][reason] += 1
            if pair:
                votes[edge][pair] += 1

    threshold = np.quantile(list(counts.values()), MAIN_EDGE_QUANTILE)
    main = {edge for edge, count in counts.items() if count >= threshold}
    rows = []
    for edge in main:
        a, b = edge
        x1, y1 = nodes[a]
        x2, y2 = nodes[b]
        if np.hypot(x2 - x1, y2 - y1) == 0:
            continue
        pair, count = votes[edge].most_common(1)[0] if votes[edge] else (None, 0)
        rows.append(dict(
            edge=edge, start_node=a, end_node=b, x1=x1, y1=y1, x2=x2, y2=y2,
            edge_count=counts[edge], path_ids=sorted(path_ids[edge]),
            upstream_lineage=pair[0] if pair else np.nan,
            downstream_lineage=pair[1] if pair else np.nan,
            branch_pair="_to_".join(pair) if pair else np.nan,
            branch_pair_votes=count, is_allowed_branch_pair=pair in reference_edge_set,
            is_local_transition_edge=bool(pair),
            transition_reason=reasons[edge].most_common(1)[0][0]))
    return pd.DataFrame(rows)


def project_points_to_segments(points_xy, segments_df):
    x1 = segments_df['x1'].to_numpy()
    y1 = segments_df['y1'].to_numpy()
    x2 = segments_df['x2'].to_numpy()
    y2 = segments_df['y2'].to_numpy()
    dx = x2 - x1
    dy = y2 - y1
    denom = dx * dx + dy * dy

    records = []
    for cell_name, px, py in points_xy:
        t = ((px - x1) * dx + (py - y1) * dy) / denom
        t = np.clip(t, 0, 1)
        proj_x = x1 + t * dx
        proj_y = y1 + t * dy
        dist = np.sqrt((px - proj_x) ** 2 + (py - proj_y) ** 2)
        best_i = int(np.argmin(dist))
        best_segment = segments_df.iloc[best_i]

        records.append({
            'cell_name': cell_name,
            'best_edge': best_segment['edge'],
            'best_edge_count': best_segment['edge_count'],
            'projection_x': proj_x[best_i],
            'projection_y': proj_y[best_i],
            'projection_distance': dist[best_i],
            'fraction_on_segment': t[best_i],
            'projected_branch_pair': best_segment['branch_pair'],
            'projected_branch_upstream_lineage': best_segment['upstream_lineage'],
            'projected_branch_downstream_lineage': best_segment['downstream_lineage'],
            'projected_branch_pair_votes': best_segment['branch_pair_votes'],
            'is_allowed_projected_branch_pair': best_segment['is_allowed_branch_pair'],
        })
    return pd.DataFrame(records).set_index('cell_name')


def identify_intermediate_cells(query, cell_ids, paths, labels, nodes, groups, types):
    """Pass full unrotated query coordinates and the selected cohort IDs separately.

    labels maps milestones to original integer clusters. groups holds curated
    regions. Return cell annotations, main edges and the cohort distance cutoff.
    """
    names = lineage_names(groups, types)
    nodes, regions, rotated = _rotate_frame(nodes, groups, query)
    edges = transition_edges(paths, labels, nodes, regions, names)
    segments = edges[edges.is_local_transition_edge]
    cells = rotated.reindex(cell_ids).dropna().copy()
    matches = [[g for g, shape in regions.items() if shape.intersects(Point(p))]
               for p in cells.to_numpy()]
    cells["Clade_Label"] = [";".join(hit) or "Unassigned" for hit in matches]
    cells["is_extra_clade"] = cells.Clade_Label.eq("Unassigned")
    cells["Final_Label"] = [
        "Clade_" + ";".join(dict.fromkeys(names[g] for g in hit))
        if hit else "Unassigned_extra_clade" for hit in matches]
    cells["branch_projection_label"] = "terminal_clade_associated"
    outside = cells.loc[cells.is_extra_clade, rotated.columns]
    if outside.empty:
        return cells, edges, np.nan
    if segments.empty:
        raise ValueError("No eligible reference transition segments.")
    projected = project_points_to_segments(outside.itertuples(name=None), segments)
    cutoff = projected.projection_distance.quantile(DISTANCE_QUANTILE)
    cells = cells.join(projected)
    close = cells.is_extra_clade & (cells.projection_distance <= cutoff)
    cells.loc[cells.is_extra_clade, "branch_projection_label"] = "distant_or_peripheral_unassigned"
    cells.loc[close, "branch_projection_label"] = "local_transition_intermediate_candidate"
    allowed = cells.is_allowed_projected_branch_pair.eq(True)
    cells.loc[close & allowed, "Final_Label"] = "Intermediate_" + cells.loc[close & allowed, "projected_branch_pair"]
    cells.loc[close & ~allowed, "Final_Label"] = "Unassigned_implausible_transition_" + cells.loc[close & ~allowed, "projected_branch_pair"]
    return cells, edges, cutoff
