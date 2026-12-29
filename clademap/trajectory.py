import heapq
from collections import defaultdict
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.spatial import KDTree
from scipy.spatial.distance import pdist
import pyVIA.core as via


def reconstruct_trajectory(ref):
    """Bundle VIA paths on the reference UMAP using the RNA settings."""
    model = via.VIA(
        ref.obsm["X_pca"][:, :30], true_label=ref.obs["celltype"].tolist(),
        root_user=["neuroepithelial"], dataset="wt", random_seed=42,
        knn=20, memory=80, preserve_disconnected=False,
        edgepruning_clustering_resolution=0.15,
        edgepruning_clustering_resolution_local=1,
        cluster_graph_pruning=0.15, neighboring_terminal_states_threshold=4,
        too_big_factor=0.3,
    )
    model.run_VIA()
    model.embedding = ref.obsm["X_umap"]
    model.hammerbundle_milestone_dict = via.make_edgebundle_milestone(
        via_object=model, n_milestones=150, decay=0.6, initial_bandwidth=0.2,
        global_visual_pruning=0.2, sc_labels_numeric=ref.obs["stage_numeric"].tolist(),
    )
    return model


def split_bundles(frame):
    """Number rounded coordinates in encounter order. NaNs separate paths."""
    rounded = frame.dropna(subset=["x", "y"]).copy()
    rounded["x_round"] = rounded["x"].round(2)
    rounded["y_round"] = rounded["y"].round(2)
    unique = dict.fromkeys((r.x_round, r.y_round) for _, r in rounded.iterrows())
    coords = dict(enumerate(unique))
    lookup = {xy: i for i, xy in coords.items()}
    paths, path = [], []
    for _, row in frame.reset_index().iterrows():
        x, y = row["x"], row["y"]
        if pd.isna(x) or pd.isna(y):
            if path:
                paths.append(path)
                path = []
        else:
            key = (round(x, 2), round(y, 2))
            if key in lookup:
                path.append(lookup[key])
    if path:
        paths.append(path)
    return paths, coords


def merge_nodes(paths, coords):
    """Preserve the original greedy order and representative coordinates."""
    points = list(set((n, coords[n]) for p in paths for n in p))
    ids, xy = zip(*points)
    neighbors = defaultdict(set)
    for (a, b), distance in zip(combinations(ids, 2), pdist(xy)):
        if distance < 0.10:
            neighbors[a].add(b)
            neighbors[b].add(a)

    roots = {}
    for node, nearby in neighbors.items():
        if node not in roots:
            for other in nearby - roots.keys():
                roots[other] = node
            roots[node] = node
    merged = [[roots.get(n, n) for n in p] for p in paths]
    return merged, {n: coords[n] for p in merged for n in p}


def point_in_circle(p, c, R):
    px, py = p
    cx, cy = c
    return (px - cx)**2 + (py - cy)**2 <= R*R

def dist_point_to_segment(p, a, b):
    """Distance from a point to a segment."""
    px, py = p
    ax, ay = a
    bx, by = b
    abx, aby = bx - ax, by - ay
    apx, apy = px - ax, py - ay
    ab2 = abx**2 + aby**2
    if ab2 == 0.0:
        return np.hypot(apx, apy)
    t = max(0.0, min(1.0, (apx * abx + apy * aby) / ab2))
    cx, cy = ax + t * abx, ay + t * aby
    return np.hypot(px - cx, py - cy)

def segment_intersects_circle(a, b, c, R):
    """Test the exclusion disk, including its boundary."""
    if point_in_circle(a, c, R) or point_in_circle(b, c, R):
        return True
    d = dist_point_to_segment(c, a, b)
    return d <= R


def build_graph(paths, coords):
    """Apply the RNA reference exclusion disk before adding undirected edges."""
    center = coords[5808]
    radius = np.linalg.norm(np.array(coords[14063]) - coords[18904]) / 2 + 0.05
    graph = defaultdict(list)
    for path in paths:
        for i, j in zip(path, path[1:]):
            a, b = coords[i], coords[j]
            if segment_intersects_circle(a, b, center, radius):
                continue
            distance = np.linalg.norm(np.array(a) - b)
            graph[i].append((j, distance))
            graph[j].append((i, distance))
    return graph


def dijkstra(adj, start, end):
    heap = [(0, start, [])]
    visited = set()
    while heap:
        cost, node, path = heapq.heappop(heap)
        if node in visited:
            continue
        path = path + [node]
        if node == end:
            return path
        visited.add(node)
        for neighbor, w in adj[node]:
            if neighbor not in visited:
                heapq.heappush(heap, (cost + w, neighbor, path))
    return None


def milestone_types(bundle, celltypes):
    labels = pd.DataFrame({"milestone": bundle["sc_milestone_labels"],
                           "celltype": celltypes})
    counts = labels.groupby(["milestone", "celltype"], observed=False).size()
    table = counts.reset_index(name="count")
    winners = table.loc[table.groupby("milestone", observed=True)["count"].idxmax()]
    return dict(zip(winners.milestone, winners.celltype))


def root_candidate(bundle, types):
    """Highest degree among milestones dominated by neuroepithelial cells."""
    edges = bundle["edges"]
    degree = pd.concat([edges.source, edges.target]).value_counts()
    candidates = [n for n, label in types.items() if label == "neuroepithelial"]
    return degree[degree.index.isin(candidates)].idxmax()


def reference_paths(model, root=84):
    """Rebuild the original RNA tree. Root and disk IDs are atlas-specific."""
    bundle = model.hammerbundle_milestone_dict
    paths, nodes = merge_nodes(*split_bundles(bundle["hammerbundle"]))
    graph = build_graph(paths, nodes)
    milestones = bundle["milestone_embedding"][["x", "y"]].to_numpy()
    tree = KDTree(list(nodes.values()))
    _, nearest = tree.query(milestones, k=1)
    ids = list(nodes)
    targets = [ids[i] for i in nearest]
    paths = {}
    for m, start in enumerate(targets):
        if m != root:
            path = dijkstra(graph, start, targets[root])
            if path is not None:
                paths[m] = path
    return paths, nodes, milestones
