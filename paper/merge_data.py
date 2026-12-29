adata_list = [month_1, month_2,month_3,month_4,month_6,month_10,year_1a,year_1b,year_1c,year_1d,
year_2a,year_2b,year_3,year_4,year_6,year_8,year_10a,year_10b,year_12,year_14,year_16,year_17,year_20a,year_20b]

import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp


cleaned_list = []

for i, adata in enumerate(adata_list, start=1):
    print(f"\n Checking dataset {i} ...")
    # Ensure gene names are numpy array
    gene_names = np.array(adata.var_names)
    # Find duplicate genes
    unique_genes, counts = np.unique(gene_names, return_counts=True)
    dup_genes = unique_genes[counts > 1]
    print(f"Found {len(dup_genes)} duplicated genes")
    if len(dup_genes) == 0:
        cleaned_list.append(adata)
        continue
    # Convert to CSR for efficient column operations
    if sp.issparse(adata.X):
        adata.X = adata.X.tocsr()
    keep_indices = []
    # For each duplicated gene, keep the one with the highest total expression
    for gene in dup_genes:
        indices = np.where(gene_names == gene)[0]
        total_expr = [adata.X[:, idx].sum() for idx in indices]
        keep_idx = indices[np.argmax(total_expr)]
        keep_indices.append(keep_idx)
    # Indices of non-duplicated genes
    all_indices = np.arange(len(gene_names))
    non_dup_indices = np.setdiff1d(
        all_indices, np.concatenate([np.where(gene_names == g)[0] for g in dup_genes])
    )
    # Merge and deduplicate indices
    keep_indices = np.unique(np.concatenate([keep_indices, non_dup_indices]))
    # Keep only the selected genes
    adata_cleaned = adata[:, keep_indices].copy()
    adata_cleaned.var_names_make_unique()
    cleaned_list.append(adata_cleaned)
    print(f" Duplicates removed. Remaining genes: {len(adata_cleaned.var_names)}")

adata_list = cleaned_list
print("\n All datasets cleaned successfully!")



common_genes = set(cleaned_list[0].var_names)
for ad in cleaned_list[1:]:
    common_genes &= set(ad.var_names)
common_genes = sorted(list(common_genes))  
print(f"共有基因数: {len(common_genes)}")
adata_list_common = [ad[:, common_genes].copy() for ad in adata_list]

batch_keys = ["1m","2m","3m","4m","6m","10m","1ay","1by","1cy","1dy","2ay","2by","3y","4y",
"6y","8y","10ay","10by","12y","14y","16y","17y","20ay","20by"]
adata_merged = sc.concat(
    cleaned_list,
    join="inner",           
    label="sample",          
    keys=batch_keys,        
    index_unique=None      
)
stages = ["1m","2m","3m","4m","6m","10m","1y","1y","1y","1y","2y","2y","3y","4y",
"6y","8y","10y","10y","12y","14y","16y","17y","20y","20y"]

import pandas as pd

stage_dict = dict(zip(batch_keys, stages))

adata_merged.obs["stage"] = adata_merged.obs["sample"].map(stage_dict)

organ = "cortex"
author = "Herring"
year = "2022"
sample = adata_merged.obs["sample"]
stage = adata_merged.obs["stage"]
barcodes = adata_merged.obs_names

adata_merged.obs_names = [
    f"cortex_Herring_2022_{sample}_{stage}_{barcode}"
    for sample, stage, barcode in zip(adata_merged.obs["sample"], adata_merged.obs["stage"], adata_merged.obs_names)
]
sepp_adata.obs_names.str.split("_").str[2].unique()
sepp_adata.obs_names = [
    f"cerebellum_Sepp_2022_{sample}_{stage}_{barcode}"
    for sample, stage, barcode in zip(sepp_adata.obs["batch"], sepp_adata.obs["development_stage"], sepp_adata.obs_names.str.split("_").str[3])
]
sepp_adata.obs_names = sepp_adata.obs_names.str.replace(" stage", "-stage", regex=False)

import pandas as pd

id_to_name = dict(zip(features["gene_ids"], features["index"]))
mapped_names = pd.Series(sepp_adata.var_names).map(id_to_name)
mapped_names = mapped_names.fillna(pd.Series(sepp_adata.var_names))
sepp_adata.var_names = mapped_names.values

jiao_adata = sc.read_h5ad("/home4/lx/jiao_2023_wholebrain/jiao_adata.h5ad")

all_wt_adata = [jiao_adata,herring_adata,sepp_adata,zhou_adata]


common_genes = set(all_wt_adata[0].var_names)
for ad in all_wt_adata[1:]:
    common_genes &= set(ad.var_names)
common_genes = sorted(list(common_genes))  
print(f"共有基因数: {len(common_genes)}")
all_wt_adata_common = [ad[:, common_genes].copy() for ad in all_wt_adata]

batch_keys = ["Jiao","Herring","Sepp","Zhou"]
all_wt_adata_merged = sc.concat(
    all_wt_adata_common,
    join="inner",           
    label="dataset",          
    keys=batch_keys,        
    index_unique=None      
)

all_wt_adata_merged.obs["stage"] = all_wt_adata_merged.obs_names.str.split("_").str[4]

import numpy as np
mask = all_wt_adata_merged.obs["stage"].isin(['10', '18', '4', '6', '8', '14', '21', '12'])
all_wt_adata_merged.obs.loc[mask, "stage"] = "pcw" + all_wt_adata_merged.obs.loc[mask, "stage"]


stage_map = {
    'newborn-stage (0-28 days)': '1m',
    '9-month-old-stage': '9m',
    '6-month-old-stage': '6m',
    '3-year-old-stage': '3y',
    '7-month-old-stage': '7m',
    '1.2y': '1y',
    '2.1y': '2y',
    '3.2y': '3y',
    '4.3y': '4y',
    '6.7y': '7y',
    "14.7y": "15y",
    "15.3y": "15y",
    "18.5y": "19y",

}

all_wt_adata_merged.obs["stage"] = all_wt_adata_merged.obs["stage"].replace(stage_map)




def categorize_age(age):
    if "pcw" in age:  
        return age
    elif "m" in age:
        return "infant"
    elif "y" in age:
        try:
            years = float(age.replace("y", ""))
        except ValueError:
            return np.nan
        if 0 <= years < 3:
            return "infant"
        elif 3 <= years <= 11:
            return "childhood"
        elif 12 <= years <= 18:
            return "adolescence"
        elif years >= 19:
            return "adult"
    else:
        return np.nan


all_wt_adata_merged.obs["age_group"] = all_wt_adata_merged.obs["stage"].apply(categorize_age)


print(all_wt_adata_merged.obs["age_group"].value_counts())

all_wt_adata_merged.obs["region"] = all_wt_adata_merged.obs_names.str.split("_").str[0]
region_map = {"cerebral-cortex":"cortex"}
all_wt_adata_merged.obs["region"] = all_wt_adata_merged.obs["region"].replace(region_map)
all_wt_adata_merged.write_h5ad("/home4/lx/all_wt_data/childhood_data/all_wt_adata_merged.h5ad")

all_wt_adata_merged.layers["raw_counts"] = all_wt_adata_merged.X.copy()
# Normalizing to median total counts
sc.pp.normalize_total(all_wt_adata_merged)
# Logarithmize the data
sc.pp.log1p(all_wt_adata_merged)
sc.pp.highly_variable_genes(all_wt_adata_merged, n_top_genes=2000, batch_key="dataset")
sc.tl.pca(all_wt_adata_merged)
sc.pp.neighbors(all_wt_adata_merged)
sc.tl.umap(all_wt_adata_merged)
sce.pp.harmony_integrate(all_wt_adata_merged,'dataset')
sc.pp.neighbors(all_wt_adata_merged, n_neighbors=20, n_pcs=15, use_rep='X_pca_harmony')
sc.tl.umap(all_wt_adata_merged)
all_wt_adata_merged.write_h5ad("/home4/lx/all_wt_data/childhood_data/all_wt_adata_merged_integrated.h5ad")