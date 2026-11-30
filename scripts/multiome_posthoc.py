import pandas as pd
import muon as mu
import scanpy as sc
import anndata as ad



sequenced_metadata_df = pd.read_csv(snakemake.input.sequenced_metadata)
matched_samples = ['PCA-' + x.split('_')[1] for x in sequenced_metadata_df['Final name']]

mdata = mu.read_h5mu(snakemake.input.old_mdata)

mdata = mdata[mdata.obs['CARD_ID'].isin(matched_samples)].copy()

joint_latent = mdata.obsm["X_multivi"] 

adata_sketch = ad.AnnData(obs=mdata.obs.copy())
adata_sketch.obsm["X_multivi"] = joint_latent

sc.pp.neighbors(adata_sketch, use_rep='X_multivi')

sc.tl.umap(
    adata_sketch, 
    init_pos="random",  
    min_dist=0.3,     # Tightens local packing to make clusters distinct
    maxiter=600,       # Gives the random initialization more cycles to resolve forces
    copy=False
)

mdata.obsm["X_umap"] = adata_sketch.obsm["X_umap"].copy()
mdata.uns["neighbors"] = adata_sketch.uns["neighbors"].copy()
# Sync modality configurations
mdata.update()

# Calculate the leiden distance from the nearest neighbors, use a couple resolutions
sc.tl.leiden(mdata, key_added='leiden', flavor = 'igraph')
sc.tl.leiden(mdata, key_added='leiden_2', resolution = 2, flavor = 'igraph')

# Make sure samples have their CARD_ID
for modality in ['rna', 'atac', 'chromvar']:
    mdata.mod[modality].obs['CARD_ID'] = [x.split('-1_')[1] for x in mdata.mod[modality].obs_names]

mdata.write_h5mu(snakemake.output.mdata, compression = 'gzip')