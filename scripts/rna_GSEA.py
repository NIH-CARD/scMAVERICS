import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc
import gseapy as gp
import muon as mu

# Load in cell type AnnData object
adata = mu.read_h5mu(snakemake.input.adata_path).mod['rna']

# Filter based on condition to test
disease_adata = adata[
    (adata.obs[snakemake.params.separating_cluster] == snakemake.params.cell_type) &
    (adata.obs[snakemake.params.disease_param].isin([snakemake.params.control, snakemake.params.disease]))
    ].copy()

# Add one-hot column for disease comparison, sort the AnnData object
disease_adata.obs['disease'] = pd.Categorical(
    disease_adata.obs[snakemake.params.disease_param], 
    categories=[snakemake.params.disease, snakemake.params.control], 
    ordered=True)
indices = disease_adata.obs.sort_values(['disease']).index
disease_adata = disease_adata[indices,:].copy()

# Import same ontology dataset as used in GREAT, reformat for GSEA
greatpy_go_set_df = pd.read_csv(snakemake.input.ontologies, delimiter=';')
greatpy_go_set_df['key'] = greatpy_go_set_df['name'] + ' (' + greatpy_go_set_df['id'] + ')'
go_mf = greatpy_go_set_df[['key', 'symbol']].groupby('key')['symbol'].apply(list).to_dict()

selected_gene_sets = [
    'KEGG_2021_Human',
    'Reactome_Pathways_2024',
    'GO_Biological_Process_2023',
    'MSigDB_Hallmark_2020',
    'CellMarker_2024'
]

# Calculate GSEA enrichment
res = gp.gsea(
    data=disease_adata.to_df().T, # row -> genes, column-> samples
    gene_sets = selected_gene_sets, #go_mf,
    cls=disease_adata.obs.disease,
    permutation_num=1000,
    permutation_type='phenotype',
    outdir=None,
    method='log2_ratio_of_classes', # signal_to_noise
    threads= snakemake.threads # Speed up enrichment analysis
    )

# Save file
res.res2d.to_csv(snakemake.output.cell_disease_GSEA, index=False)