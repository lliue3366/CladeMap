from collections import Counter, defaultdict
from math import sqrt
import ast
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial import Delaunay
from shapely.geometry import MultiPoint
from shapely.ops import polygonize, unary_union


def read_paths(filename):
    """Index the saved rootward graph paths by milestone ID."""
    table = pd.read_csv(filename, index_col=0).T
    return {int(row["milstones"]): ast.literal_eval(row["path_nodes"])
            for _, row in table.iterrows()}


def group_paths(paths):
    """Compare node sets, then cluster rows of the Jaccard matrix."""
    sets = [set(p) for p in paths.values()]
    similarity = [[len(a & b) / len(a | b) for b in sets] for a in sets]
    tree = linkage(similarity, method="average", metric="euclidean")
    labels = fcluster(tree, 10, criterion="maxclust")
    return dict(zip(paths, labels))



# Final RNA notebook, G1 through G10 in order.
RNA_TERMINALS = (14, 140, 71, 122, 90, 78, 143, 20, 112, 63)


def representatives(paths, labels, nodes):
    """Select the longest Euclidean path in each initial cluster."""
    def length(m):
        xy = [nodes[n] for n in paths[m]]
        return sum(sqrt((x-u)**2 + (y-v)**2) for (x,y), (u,v) in zip(xy, xy[1:]))

    return {g: max((m for m in paths if labels[m] == g), key=length)
            for g in sorted(set(labels.values()))}


def junctions(paths, labels, terminals):
    """First node touching a directed edge reused by multiple groups."""
    edge_groups = defaultdict(set)
    for m, path in paths.items():
        for edge in zip(path, path[1:]):
            edge_groups[edge].add(labels[m])
    shared = {n for edge, groups in edge_groups.items() if len(groups) > 1 for n in edge}
    return {g: next(n for n in paths[m] if n in shared) for g, m in terminals.items()}


def curate_regions(paths, labels, nodes, milestones, terminals=None):
    """Apply the human RNA adjustments to the ten original path groups."""
    if terminals is None:
        terminals = dict(enumerate(RNA_TERMINALS, 1))
    roots = junctions(paths, labels, terminals)
    remove = {5: {35, 96, 101, 15, 34, 113, 109},
              10: {1, 60, 80, 118, 24, 133, 104, 81, 130}}
    groups = {}
    for g, root in roots.items():
        pairs = [(m, milestones[m]) for m in paths if labels[m] == g]
        pairs.append((root, nodes[root]))
        groups[g] = [(n, xy) for n, xy in pairs if n not in remove.get(g, ())]
    for target, source in [(1, 2), (4, 7)]:
        groups[target] = list(dict(groups[target] + groups.pop(source)).items())

    return {f"G{g}": {"nodes": [n for n, xy in pairs],
                      "coords": np.array([xy for n, xy in pairs], dtype=np.float32)}
            for g, pairs in groups.items()}


def lineage_names(groups, types):
    """Majority milestone annotation in each curated group."""
    names = {}
    for group, values in groups.items():
        votes = Counter(types[n] for n in values["nodes"] if types.get(n) is not None)
        names[group] = votes.most_common(1)[0][0] if votes else group
    return names


def boundary(coords, alpha=0.05):
    """Original alpha-shape construction for the projection regions."""
    points = np.asarray(coords)
    if len(points) < 3:
        return MultiPoint(list(points)).convex_hull
    tri = Delaunay(points)
    edges = set()
    for ia, ib, ic in tri.simplices:
        pa, pb, pc = points[ia], points[ib], points[ic]
        a, b, c = np.linalg.norm(pb - pa), np.linalg.norm(pc - pb), np.linalg.norm(pa - pc)
        s = (a + b + c) / 2.0
        area = max(np.sqrt(s * (s - a) * (s - b) * (s - c)), 1e-10)
        circum_r = a * b * c / (4.0 * area)
        if circum_r < 1.0 / alpha:
            edges.update([(ia, ib), (ib, ic), (ic, ia)])
    edge_points = [(tuple(points[i]), tuple(points[j])) for i, j in edges]
    triangles = list(polygonize(edge_points))
    return unary_union(triangles)
