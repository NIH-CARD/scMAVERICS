import numpy as np
import pandas as pd
import scanpy as sc
import dreampy as dp

# Import pseudobulked data as an AnnData object
# This needs to be Sample-Celltype by gene
pb = sc.read_h5ad(snakemake.input.pseudo_rna)

# Parameters to slice 
celltype_param = snakemake.params.celltype_params
celltype = snakemake.params.celltype
diagnosis_param = snakemake.params.diagnosis_param
control = snakemake.params.control
disease = snakemake.params.disease

# These variables are needed in the Dreampy analysis
pb = pb[(pb.obs[diagnosis_param].isin([control, disease])) & (pb.obs['celltype'] == celltype)]
pb.obs['n_cells'] = pb.obs['psbulk_cells']
pb.obs['assays'] = pb.obs[celltype_param]
pb.obs['AAD'] = pb.obs['AAD'].astype(float)
pb.obs['PMI'] = pb.obs['PMI'].astype(float)

# Preprocessing
pb = dp.filter_samples(pb, min_cells=10, min_samples=3)
pb = dp.compute_tmm_factors(pb, assay_col=celltype_param)
assays = dp.filter_by_expr(pb, assay_col=celltype_param)

# These variables are needed in the Dreampy analysis
nf = pb.obs["norm_factors"].values
geo_mean = np.exp(np.mean(np.log(nf)))

# log2CPM
comparison_assay_pb = dp.log2cpm(pb)

# Mixed-model fitting
fit = dp.fit_models(
    pb,
    formula=snakemake.params.formula,
    reml=True,
    n_jobs=snakemake.threads,
    assay_name=celltype,
)
print(f"  fit: {fit}")

# eBayes
fit_eb = dp.ebayes(fit)
print(f"  eBayes: s2_prior={fit_eb.s2_prior:.4f}, "
    f"df_prior={fit_eb.df_prior:.1f}")

# Results table
results = dp.get_results(fit_eb, assay_name=celltype)

results.to_csv(snakemake.output.output_DGE_data, index = False)
