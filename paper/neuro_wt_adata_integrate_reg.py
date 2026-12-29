#根据dataset去批次 并作回归
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["VECLIB_MAXIMUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"
import scanpy as sc
import scanpy.external as sce 
import harmonypy as hm 
import matplotlib.pyplot as plt
neuro_all_wt_adata_1 = sc.read_h5ad("/home4/lx/all_wt_data/childhood_data/neuro_all_wt_adata_1.h5ad")
neuro_all_wt_adata_1.X = neuro_all_wt_adata_1.layers["raw_counts"].copy()
sc.pp.calculate_qc_metrics(
    neuro_all_wt_adata_1, inplace=True, log1p=True
)
sc.pp.normalize_total(neuro_all_wt_adata_1, target_sum=1e4)
sc.pp.log1p(neuro_all_wt_adata_1)
sc.pp.highly_variable_genes(neuro_all_wt_adata_1, n_top_genes=2000, batch_key="dataset")
neuro_all_wt_adata_1.layers["scaled"] = neuro_all_wt_adata_1.X.toarray()
sc.pp.regress_out(neuro_all_wt_adata_1, ["total_counts"], layer="scaled")
sc.pp.scale(neuro_all_wt_adata_1, max_value=10, layer="scaled")
sc.pp.pca(neuro_all_wt_adata_1, layer="scaled")
sce.pp.harmony_integrate(neuro_all_wt_adata_1,'dataset')
sc.pp.neighbors(neuro_all_wt_adata_1, n_neighbors=20, n_pcs=15, use_rep='X_pca_harmony')
sc.tl.umap(neuro_all_wt_adata_1)
neuro_all_wt_adata_1.write_h5ad("/home4/lx/all_wt_data/childhood_data/neuro_all_wt_adata_1_integrated_1.h5ad")


