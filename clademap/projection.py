import scanpy as sc
from shapely.geometry import Point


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
