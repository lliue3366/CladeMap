import scanpy as sc
import scanpy.external as sce


def embed_reference(ref):
    """Transform a reference with raw_counts and dataset in place."""
    ref.X = ref.layers["raw_counts"].copy()
    sc.pp.calculate_qc_metrics(
        ref, inplace=True, log1p=True
    )
    sc.pp.normalize_total(ref, target_sum=1e4)
    sc.pp.log1p(ref)
    sc.pp.highly_variable_genes(ref, n_top_genes=2000, batch_key="dataset")
    ref.layers["scaled"] = ref.X.toarray()
    sc.pp.regress_out(ref, ["total_counts"], layer="scaled")
    sc.pp.scale(ref, max_value=10, layer="scaled")
    sc.pp.pca(ref, layer="scaled")
    sce.pp.harmony_integrate(ref,'dataset')
    sc.pp.neighbors(ref, n_neighbors=20, n_pcs=15, use_rep='X_pca_harmony')
    sc.tl.umap(ref)
    return ref
