import scanpy as sc
import decoupler as dc
import muon as mu
import anndata as ad
ad.settings.allow_write_nullable_strings = True

# Open atac
adata = mu.read(snakemake.input.mdata + "/mod/atac")
region = snakemake.params.region
adata = adata[adata.obs[snakemake.params.region_param] == region]


# Get pseudo-bulk profile, summing all raw counts by cell type and sample
pdata = dc.pp.pseudobulk(
    adata,
    sample_col=snakemake.params.sample_key,
    groups_col=snakemake.params.separating_cluster,
    mode='sum'
)

# Filter out samples that have 
dc.pp.filter_samples(pdata, min_cells=snakemake.params.min_cells)

# Store raw counts in layers
pdata.layers["counts"] = pdata.X.copy()

# Normalize, scale and compute pca
sc.pp.normalize_total(pdata)
sc.tl.pca(pdata)

# Return raw counts to X
dc.pp.swap_layer(adata=pdata, key="counts", inplace=True)

# Save pseudobulked atac data
pdata.write_h5ad(snakemake.output.pseudo_atac, compression='gzip')
