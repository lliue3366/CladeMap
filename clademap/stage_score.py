import numpy as np
from scipy.spatial import cKDTree


def stage_score(ref, query, stage_map):
    """Transfer ordinal scores in unrotated UMAP coordinates."""
    stages = np.array([stage_map[a] for a in ref.obs["age_group"]])
    distances, indices = cKDTree(ref.obsm["X_umap"]).query(query.obsm["X_umap"], k=10)
    weights = 1 / (distances + 1e-6)
    weights /= weights.sum(axis=1, keepdims=True)
    return (stages[indices] * weights).sum(axis=1)
