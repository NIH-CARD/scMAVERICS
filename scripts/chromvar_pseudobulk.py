import muon as mu
import scanpy as sc
import anndata as ad
ad.settings.allow_write_nullable_strings = True

chromvar  = mu.read(snakemake.input.mdata + "/mod/chromvar")
region = snakemake.params.region
chromvar = chromvar[chromvar.obs[snakemake.params.region_param] == region]

chromvar.obs['Sample-celltype'] = chromvar.obs[snakemake.params.sample_key].astype(str) + '_' + chromvar.obs[snakemake.params.separating_cluster].astype(str)
pchromvar = sc.get.aggregate(
    chromvar, 
    by='Sample-celltype', 
    func = 'mean'
    )
pchromvar.X = pchromvar.layers['mean']

pchromvar.write_h5ad(snakemake.output.pseudobulk_chromvar, compression='gzip')
