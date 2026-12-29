import ast
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial import Delaunay
from shapely.geometry import Polygon
from shapely.ops import unary_union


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


def boundary(coords, alpha=0.05):
    """Combine triangles whose circumradius is below 1/alpha."""
    xy = np.asarray(coords, dtype=float)
    triangles = []
    for a, b, c in xy[Delaunay(xy).simplices]:
        area = Polygon([a, b, c]).area
        sides = np.linalg.norm([a-b, b-c, c-a], axis=1)
        if area and sides.prod() / (4 * area) < 1 / alpha:
            triangles.append(Polygon([a, b, c]))
    return unary_union(triangles)
