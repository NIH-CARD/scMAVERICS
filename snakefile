
import pandas as pd
import os

"""========================================================================="""
"""                                 Parameters                              """
"""========================================================================="""

configfile: "config.yaml"
"""File locations"""
data_dir = '/data/CARD_singlecell/Brain_atlas/PCA_Multiome/' # Define the data directory, explicitly
work_dir = '/data/CARD_singlecell/PCA_multiome/' # Define the working directory, explictly as the directory of this pipeline
metadata_table = work_dir+'input/metadata.csv' # Define where the metadata data exists for each sample to be processed
gene_markers_file = work_dir+'input/first_pass_genes.csv' # Define where celltypes/cell marker gene 

"""Metadata parameters"""
seq_batch_key = 'batch' # Key for sequencing batch, used for directory search`
sample_key = 'CARD_ID' # Key for samples, required in aggregating while preserving sample info


samples = pd.read_csv(metadata_table)[sample_key].tolist()
disease_param = 'Path Diag' # Name of the disease parameter
control = 'control' # Define disease states
diseases = ['AD', 'AD (PCA)'] # Disease states to compare, keep as list of strings, unnecessary 
disease_comparisons = ['control vs. PD', 'control vs. DLB', 'PD vs. DLB']
cell_types = pd.read_csv(gene_markers_file)['source'] # Define the cell types to look for, from gene marker file
design_covariates = ['Age','Sex'] # Design factors/covariates for DGEs and DARs
reference_genome = '/fdb/cellranger-arc/refdata-cellranger-arc-GRCh38-2024-A/fasta/genome.fa' 
genome_length = '/fdb/cellranger-arc/refdata-cellranger-arc-GRCh38-2024-A/star/chrNameLength.txt'
cell_cycle_gene_file = work_dir + 'input/lab_cell_cycle_genes.txt'

"""Quality control thresholds"""
mito_percent_thresh = 15 # Maximum percent of genes in a cell that can be mitochondrial
ribo_percent_thresh = 10 # Maximum percent of genes in a cell that can be ribosomal
doublet_thresh = 0.15 # Maximum doublet score for a cell, computed by scrublet
min_genes_per_cell = 250 # Minimum number of unique genes in a cell
min_peak_counts = 1000 # Minimum number of fragments per cell
min_tsse = 2.5 # Minimum transcription start site enrichment

""" Samples processed so far, remove once all samples have been sequenced"""
metadata_df = pd.read_csv(work_dir + 'input/metadata.csv')
working_samples = metadata_df['CARD_ID'].to_list()
working_batches = metadata_df['batch'].to_list()

"""SPL samples"""
SPL_samples = metadata_df[metadata_df['Brain region'] == 'Superior Parietal']['CARD_ID'].to_list()
SPL_batches = metadata_df[metadata_df['Brain region'] == 'Superior Parietal']['batch'].to_list()

"""STL samples"""
STL_samples = metadata_df[metadata_df['Brain region'] == 'Superior Temporal']['CARD_ID'].to_list()
STL_batches = metadata_df[metadata_df['Brain region'] == 'Superior Temporal']['batch'].to_list()
batches = working_batches # Read in the list of batches and samples
samples = working_samples
subtypes = []

"""========================================================================="""
"""                                  Workflow                               """
"""========================================================================="""

# Singularity containers to be downloaded from Quay.io, done in snakemake.sh
envs = {
    'singlecell': 'envs/single_cell_gpu.sif',
    'tobias': 'envs/tobias.sif',
    'multiome': 'envs/multiome.sif',
    'scenicplus': 'envs/scenicplus.sif',
    }

rule all:
    input:
        mdata = work_dir + 'atlas/08_multiome_updated.h5mu'
"""expand(
work_dir + 'data/SPL_celltypes/{celltype}/SPL_DGE_Dreampy_results_{celltype}_{control}_{disease}.csv',
celltype = cell_types,
control = 'Control',
disease = ['AD', 'AD (PCA)']
),
expand(
work_dir + 'data/SPL_celltypes/{celltype}/SPL_DGE_Dreampy_results_{celltype}_{control}_{disease}.csv',
celltype = cell_types,
control = 'AD',
disease = 'AD (PCA)'
),
expand(
work_dir + 'data/STL_celltypes/{celltype}/STL_DGE_Dreampy_results_{celltype}_{control}_{disease}.csv',
celltype = cell_types,
control = 'Control',
disease = ['AD', 'AD (PCA)']
),
expand(
work_dir + 'data/STL_celltypes/{celltype}/STL_DGE_Dreampy_results_{celltype}_{control}_{disease}.csv',
celltype = cell_types,
control = 'AD',
disease = 'AD (PCA)'
),"""
       


# This needs to be forced to run once
"""rule cellbender:
    input:
        rna_anndata =data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/raw_feature_bc_matrix.h5',
        cwd = data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/'
    output:
        rna_anndata = data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/cellbender_gex_counts_filtered.h5'
    params:
        sample='{sample}'
    resources:
        runtime=1440, mem_mb=64000, gpu=1, gpu_model='v100x'
    shell:
        work_dir+'/scripts/cellbender_array.sh {input.rna_anndata} {input.cwd} {output.rna_anndata}'
"""

"""========================================================================="""
"""                                RNA portion                              """
"""========================================================================="""

"""
rule cellbender:
    input:
        rna_anndata =data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/raw_feature_bc_matrix.h5',
        cwd = data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/'
    output:
        rna_anndata = data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/cellbender_gex_counts_filtered.h5'
    params:
        sample='{sample}'
    resources:
        runtime=1440, mem_mb=200000, gpu=1, gpu_model='v100x'
    shell:
        work_dir+'scripts/cellbender_array.sh {input.rna_anndata} {input.cwd} {output.rna_anndata}'
"""
"""
rule rna_preprocess:
    input:
        metadata_table=metadata_table,
        rna_anndata = data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/cellbender_gex_counts_filtered.h5'
    output:
        rna_anndata = data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/01_{sample}_anndata_object_rna.h5ad'
    singularity:
        envs['multiome']
    params:
        sample='{sample}',
        sample_key = sample_key,
        cell_cycle_gene_file = cell_cycle_gene_file
    resources:
        runtime=120, mem_mb=64000, disk_mb=10000, slurm_partition='quick' 
    script:
        work_dir+'scripts/rna_preprocess.py'

rule rna_filter:
    input:        
        rna_anndata = data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/01_{sample}_anndata_object_rna.h5ad'
    output:
        rna_anndata = data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/02_{sample}_anndata_filtered_rna.h5ad'
    singularity:
        envs['multiome']
    params:
        mito_percent_thresh = mito_percent_thresh,
        doublet_thresh = doublet_thresh,
        min_genes_per_cell = min_genes_per_cell,
        ribo_percent_thresh = ribo_percent_thresh
    resources:
        runtime=120, mem_mb=100000, slurm_partition='quick' 
    script: 
        work_dir+'scripts/rna_filter.py'

rule rna_merge:
    input:
        rna_anndata=expand(
            data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/02_{sample}_anndata_filtered_rna.h5ad', 
            zip,
            batch=batches,
            sample=samples
            )
    output:
        merged_rna_anndata = work_dir+'atlas/02_filtered_anndata_rna.h5ad'
    singularity:
        envs['multiome']
    params:
        samples=samples
    resources:
        runtime=120, mem_mb=1000000, disk_mb=10000, slurm_partition='largemem' 
    script:
        work_dir+'scripts/rna_merge.py'

rule rna_feature_selection:
    input:
        merged_rna_anndata = work_dir+'atlas/02_filtered_anndata_rna.h5ad'
    output:
        hvg_rna_anndata = work_dir+'atlas/03_hvg_anndata_rna.h5ad'
    singularity:
        envs['multiome']
    params:
        num_hvgenes = config['high_var_gene_num']
    resources:
        runtime=360, mem_mb=1500000, slurm_partition='largemem'
    script:
        work_dir+'scripts/rna_feature_selection.py'

rule rna_model:
    input:
        hvg_rna_anndata = work_dir+'atlas/03_hvg_anndata_rna.h5ad'
    output:
        hvg_rna_anndata = work_dir+'atlas/04_modeled_hvg_anndata_rna.h5ad',
        model_history = work_dir+'data/model_elbo/rna_model_history.csv'
    params:
        model = work_dir+'data/models/rna/',
        sample_key = sample_key,
        random_number_seed = config['random_number_seed'],
        num_layers = config['num_layers'],
        num_latent = config['num_latent'],
        max_epoch = config['max_epoch'],
        machine_type = config['machine_type']
    resources:
        runtime=2880, mem_mb=200000, gpu=2, gpu_model="a100"
    shell:
        'scripts/rna_model.sh {input.hvg_rna_anndata} {params.sample_key} {output.model_history} {output.hvg_rna_anndata} {params.model} {params.random_number_seed} {params.num_layers} {params.num_latent} {params.max_epoch} {params.machine_type}'

rule rna_latent_transfer:
    input:
        merged_rna_anndata = work_dir + 'atlas/02_filtered_anndata_rna.h5ad',
        hvg_rna_anndata = work_dir + 'atlas/04_modeled_hvg_anndata_rna.h5ad'
    output:
        merged_rna_anndata = work_dir + 'atlas/04_modeled_anndata_rna.h5ad'
    singularity:
        envs['multiome']
    resources:
        runtime=1440, mem_mb=1000000, slurm_partition='largemem'
    script:
        work_dir+'scripts/rna_latent_transfer.py'

rule rna_annotate:
    input:
        merged_rna_anndata = work_dir+'atlas/04_modeled_anndata_rna.h5ad',
        gene_markers = work_dir+'input/first_pass_genes.csv'
    output:
        merged_rna_anndata = work_dir+'atlas/05_annotated_anndata_rna.h5ad',
    params:
        seq_batch_key = seq_batch_key,
        leiden_cluster = 'leiden_2'
    singularity:
        envs['multiome']
    resources:
        runtime=480, mem_mb=1500000, slurm_partition='largemem'
    script:
        work_dir+'scripts/rna_annotate.py'

rule rna_cluster_based_QC:
    input:
        merged_rna_anndata = work_dir+'atlas/05_annotated_anndata_rna.h5ad'
    output:
        merged_rna_anndata = work_dir+'atlas/05_QC_filtered_anndata_rna_1.h5ad',
        course_celltype = work_dir + 'figures/first_pass_RNA_UMAP_celltype.svg',
        course_counts = work_dir + 'figures/first_pass_RNA_num_genes_celltype.svg'
    singularity:
        envs['multiome']
    resources:
        runtime=240, mem_mb=1500000, slurm_partition='largemem'
    script:
        work_dir + '/scripts/rna_cluster_based_QC.py'
"""

"""========================================================================="""
"""                               ATAC portion                              """
"""========================================================================="""

rule atac_preprocess:
    input:
        fragment_file=data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/atac_fragments.tsv.gz'
    output:
        atac_anndata = data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/02_{sample}_anndata_atac.h5ad'
    singularity:
        envs['multiome']
    params:
        min_peak_counts = min_peak_counts,
        min_tsse = min_tsse,
        consensus_bed = None
    resources:
        runtime=120, mem_mb=50000, disk_mb=10000, slurm_partition='quick' 
    script:
        work_dir+'scripts/atac_preprocess.py'

"""rule atac_merge:
    input:
        adatas=expand(
            data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/02_{sample}_anndata_atac.h5ad', 
            zip,
            batch=batches,
            sample=samples
            )
    output:
        merged_atac_anndata = work_dir+'atlas/02_concat_atac.h5ad'
    singularity:
        envs['multiome']
    params:
        samples=samples,
        sample_key = sample_key
    threads:
        32
    resources:
        runtime=720, mem_mb=1000000, slurm_partition='largemem' 
    script:
        work_dir+'/scripts/atac_merge.py'"""

rule atac_fragment_pseudobulk:
    input:
        merged_rna_anndata = work_dir+'atlas/05_QC_filtered_anndata_rna.h5ad',
        merged_atac_anndata = work_dir + 'atlas/02_concat_atac.h5ad',
        fragment_file=expand(
            data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/atac_fragments.tsv.gz',
            zip,
            batch=batches,
            sample=samples
            )
    output:
        pseudo_fragment_files = work_dir + 'data/celltypes/{cell_type}/{cell_type}_fragments.bed'
    params:
        pseudobulk_param = 'celltype',
        samples=samples,
        sample_param_name = sample_key,
        cell_type = lambda wildcards, output: output[0].split("/")[-2]
    singularity:
        envs['multiome']
    threads:
        32
    resources:
        runtime=240, mem_mb=1000000, slurm_partition='largemem' 
    script:
        'scripts/atac_fragment_pseudobulk.py'

rule atac_celltype_call_peaks:
    input:
        pseudo_fragment_files = work_dir + 'data/celltypes/{cell_type}/{cell_type}_fragments.bed'
    output: 
        xls = work_dir + "data/celltypes/{cell_type}/{cell_type}_peaks.xls",
        narrow_peak = work_dir + "data/celltypes/{cell_type}/{cell_type}_peaks.narrowPeak"
    params:
        out_dir = work_dir + "data/celltypes/{cell_type}"
    resources:
        mem_mb=200000, runtime=2880
    singularity:
        envs['multiome']
    shell:
        "macs3 callpeak --treatment {input.pseudo_fragment_files} --name {wildcards.cell_type} --outdir {params.out_dir} --format BEDPE --gsize hs --qvalue 0.001 --nomodel --shift 73 --extsize 146 --keep-dup all"

rule create_bigwig:
    input:
        pseudo_fragment_file = work_dir + 'data/celltypes/{cell_type}/{cell_type}_fragments.bed',
        genome_length = genome_length
    output:
        celltype_bigwig = work_dir + 'data/celltypes/{cell_type}/{cell_type}_bigwig.bw',
        celltype_normalized_bigwig = work_dir + 'data/celltypes/{cell_type}/{cell_type}_normalized_bigwig.bw'
    resources:
        mem_mb=1000000, runtime=180,  slurm_partition='largemem'
    threads:
        16
    singularity:
        envs['multiome']
    script:
        'scripts/atac_bigwig.py'

rule celltype_bed:
    input:
        xls = work_dir + "/data/celltypes/{cell_type}/{cell_type}_peaks.xls",
        blacklist = work_dir + 'input/hg38-blacklist.bed'
    singularity:
        envs['multiome']
    resources:
        mem_mb=250000, runtime=180,  slurm_partition='quick'
    output:
        cell_bedfile = work_dir + 'data/celltypes/{cell_type}/{cell_type}_peaks.bed'
    script:
        'scripts/MACS_to_bed.py'

rule consensus_peaks:
    input:
        narrow_peaks = expand(
            work_dir + "data/celltypes/{cell_type}/{cell_type}_peaks.narrowPeak",
            cell_type = cell_types
            )
    output:
        consensus_bed = work_dir + 'data/consensus_regions.bed'
    singularity:
        envs['scenicplus']
    resources:
        runtime=120, mem_mb=50000, disk_mb=10000, slurm_partition='quick' 
    script:
        'scripts/atac_peak_consensus.py'

rule merged_consensus_peak_anndata:
    input:
        consensus_bed = work_dir + 'data/consensus_regions.bed',
        fragment_file=expand(
            data_dir + 'batch{batch}/cellranger/{sample}-ARC/outs/atac_fragments.tsv.gz',
            zip,
            batch=batches,
            sample=samples
            )
    output:
        merged_atac_anndata = work_dir + 'atlas/03_consensus_peak_atac_1.h5ad',
        temp_merged_anndata = temp(work_dir+'atlas/temp_atac_delete_later.h5ad'),
        output_files = expand(
            data_dir + 'batch{batch}/cellranger/{sample}-ARC/outs/02_{sample}_anndata_filtered_atac.h5ad',
            zip,
            batch=batches,
            sample=samples
            ),
    params:
        samples=samples,
        sample_key = sample_key
    singularity:
        envs['multiome']
    threads:
        32
    resources:
        runtime=1440, mem_mb=3000000, slurm_partition='largemem'
    script:
        'scripts/atac_merge.py'
    
rule atac_spectral:
    input:
        merged_atac_anndata = work_dir + 'atlas/03_consensus_peak_atac.h5ad'
    output:
        merged_atac_anndata = work_dir + 'atlas/04_modeled_anndata_atac.h5ad'
    params:
        num_features = 100000,
        sample_param = 'sample_id'
    singularity:
        envs['multiome']
    threads:
        32
    resources:
        runtime=1440, mem_mb=250000
    script:
        'scripts/atac_spectral.py'

"""========================================================================="""
"""                               MULTI portion                             """
"""========================================================================="""

rule merge_multiome:
    input:
        merged_atac_anndata = work_dir+'atlas/03_consensus_peak_atac.h5ad',
        merged_rna_anndata = work_dir+'atlas/05_annotated_anndata_rna.h5ad'
    output:
        multiome_object = work_dir+'atlas/03_merged_multiome.h5mu'
    singularity:
        envs['multiome']
    params:
        sample_key=sample_key
    resources:
        runtime=1440, mem_mb=3000000, slurm_partition='largemem'
    script:
        work_dir+'scripts/multiome_merge.py'
        
rule multiome_feature_selection:
    input:
        merged_atac_anndata = work_dir+'atlas/03_consensus_peak_atac.h5ad',
        merged_rna_anndata = work_dir+'atlas/05_annotated_anndata_rna.h5ad'
    output:
        multiome_object = work_dir+'atlas/04_highly_variable_multiome.h5mu'
    singularity:
        envs['multiome']
    params:
        hvg = config['high_var_gene_num'],
        hvp = config['high_var_peak_num'],
        sample_key = sample_key
    resources:
        runtime=480, mem_mb=1500000, slurm_partition='largemem'
    script:
        work_dir+'scripts/multiome_feature_selection.py'

rule multiome_multivi:
    input:
        multiome_object = work_dir+'atlas/04_highly_variable_multiome.h5mu'
    output:
        multiome_object = work_dir+'atlas/05_highly_variable_multivi_multiome.h5mu',
        model_history = work_dir+'data/model_elbo/multiome_model_history.csv'
    params:
        model = work_dir+'data/models/multiome_polaish/',
        sample_key = sample_key,
        random_number_seed = config['random_number_seed'],
        max_epoch = config['max_epoch'],
        machine_type = config['machine_type']
    threads:
        64
    resources:
        runtime=2880, mem_mb=120000, gpu=1, gpu_model='a100'
    shell:
        'scripts/multiome_model.sh {input.multiome_object} \
        {params.sample_key} {output.model_history} \
        {output.multiome_object} {params.model} \
        {params.random_number_seed} {params.max_epoch} \
        {params.machine_type}'

"""rule multiome_transfer_UMAP:
    input:
        multiome_object = work_dir+'atlas/03_merged_multiome.h5mu',
        hvg_multiome_anndata = work_dir + 'atlas/05_highly_variable_multivi_multiome.h5mu'
    output:
        multiome_object = work_dir + 'atlas/06_polished_multiome.h5mu'
    singularity:
        envs['multiome']
    resources:
        runtime=1440, mem_mb=3000000, slurm_partition='largemem'
    script:
        work_dir+'scripts/multiome_latent_transfer.py'

rule multiome_cell_type_annotation:
    input:
        multiome_object = work_dir + 'atlas/06_polished_multiome.h5mu',
        gene_markers = work_dir+'input/first_pass_genes.csv'
    output:
        multiome_object = work_dir + 'atlas/07_annotated_multiome.h5mu'
    params:
        leiden_cluster = 'leiden_2'
    container:
        envs['multiome']
    resources:
        runtime=1440, mem_mb = 1000000, slurm_partition='largemem'
    script:
        work_dir+'scripts/multome_cell_type_annotation.py'"""

rule multiome_post_hoc_filter:
    input:
        sequenced_metadata = work_dir + 'input/sequenced_samples.csv',
        old_mdata = work_dir + 'atlas/old_files/08_multiome_updated.h5mu'
    output:
        mdata = work_dir + 'atlas/08_multiome.h5mu'
    container:
        envs['multiome']
    resources:
        runtime=1440, mem_mb = 1000000, slurm_partition='largemem'
    script:
        work_dir+'scripts/multiome_posthoc.py'
"""
rule multiome_pychromvar:
    input:
        merged_multiome = work_dir + 'atlas/metacell_multiome.h5mu',
        reference_genome = reference_genome
    output:
        merged_multiome = work_dir+'atlas/metacell_multiome_chromvar.h5mu'
    params:
        chunk_size = 250000
    singularity:
        envs['multiome']
    threads:
        16
    resources:
        runtime=8640, mem_mb=3000000, slurm_partition='largemem'
    script:
        'scripts/multiome_pychromvar.py'

"""

"""========================================================================="""
"""                                SPL portion                              """
"""========================================================================="""
#### BY REGION
rule SPL_atac_fragment_pseudobulk:
    input:
        merged_rna_anndata = work_dir+'atlas/08_multiome.h5mu',
        merged_atac_anndata = work_dir + 'atlas/02_concat_atac.h5ad',
        fragment_file=expand(
            data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/atac_fragments.tsv.gz',
            zip,
            batch=SPL_batches,
            sample=SPL_samples
            )
    output:
        pseudo_fragment_files = work_dir + 'data/SPL_celltypes/{cell_type}/{cell_type}_fragments.bed'
    params:
        pseudobulk_param = 'celltype',
        samples=SPL_samples,
        sample_param_name = sample_key,
        cell_type = lambda wildcards, output: output[0].split("/")[-2]
    singularity:
        envs['multiome']
    threads:
        32
    resources:
        runtime=240, mem_mb=1000000, slurm_partition='largemem' 
    script:
        'scripts/atac_fragment_pseudobulk.py'

rule SPL_atac_celltype_call_peaks:
    input:
        pseudo_fragment_files = work_dir + 'data/SPL_celltypes/{cell_type}/{cell_type}_fragments.bed'
    output: 
        xls = work_dir + "data/SPL_celltypes/{cell_type}/{cell_type}_peaks.xls",
        narrow_peak = work_dir + "data/SPL_celltypes/{cell_type}/{cell_type}_peaks.narrowPeak"
    params:
        out_dir = work_dir + "data/SPL_celltypes/{cell_type}"
    resources:
        mem_mb=200000, runtime=2880
    singularity:
        envs['multiome']
    shell:
        "macs3 callpeak --treatment {input.pseudo_fragment_files} --name {wildcards.cell_type} --outdir {params.out_dir} --format BEDPE --gsize hs --qvalue 0.001 --nomodel --shift 73 --extsize 146 --keep-dup all"

rule SPL_rna_pseudobulk:
    input:
        mdata = work_dir + '/atlas/08_multiome.h5mu'
    output:
        pseudo_rna = work_dir+'atlas/SPL_pseudobulked_rna.h5ad',
        region_mdata = work_dir+'atlas/SPL_multiome.h5mu'
    params:
        sample_key = config['sample_key'],
        separating_cluster = 'celltype',
        region = 'Superior Parietal',
        region_param = 'Brain region',
        min_cells = 10
    singularity:
        envs['multiome']
    resources:
        runtime=240, mem_mb=1000000, slurm_partition='largemem' 
    script:
        'scripts/rna_pseudobulk.py'

rule SPL_atac_pseudobulk:
    input:
        mdata = work_dir + '/atlas/08_multiome.h5mu'
    output:
        pseudo_atac = work_dir+'atlas/SPL_pseudobulked_atac.h5ad'
    params:
        sample_key = config['sample_key'],
        separating_cluster = 'celltype',
        region = 'Superior Parietal',
        region_param = 'Brain region',
        min_cells = 10
    singularity:
        envs['multiome']
    resources:
        runtime=240, mem_mb=1000000, slurm_partition='largemem' 
    script:
        'scripts/atac_pseudobulk.py'

rule SPL_chromvar_pseudobulk:
    input:
        mdata = work_dir + '/atlas/08_multiome.h5mu'
    output:
        pseudobulk_chromvar = work_dir+'atlas/SPL_pseudobulked_chromvar.h5ad'
    params:
        sample_key = config['sample_key'],
        region = 'Superior Parietal',
        region_param = 'Brain region',
        separating_cluster = 'celltype'
    singularity:
        envs['multiome']
    resources:
        runtime=240, mem_mb=1000000, slurm_partition='largemem' 
    script:
        'scripts/chromvar_pseudobulk.py'

rule SPL_create_bigwig:
    input:
        pseudo_fragment_file = work_dir + 'data/SPL_celltypes/{cell_type}/{cell_type}_fragments.bed',
        genome_length = genome_length
    output:
        celltype_bigwig = work_dir + 'data/SPL_celltypes/{cell_type}/{cell_type}_bigwig.bw',
        celltype_normalized_bigwig = work_dir + 'data/SPL_celltypes/{cell_type}/{cell_type}_normalized_bigwig.bw'
    resources:
        mem_mb=3000000, runtime=960,  slurm_partition='largemem'
    threads:
        16
    singularity:
        envs['multiome']
    script:
        'scripts/atac_bigwig.py'

rule SPL_celltype_bed:
    input:
        xls = work_dir + "data/SPL_celltypes/{cell_type}/{cell_type}_peaks.xls",
        blacklist = work_dir + 'input/hg38-blacklist.bed'
    singularity:
        envs['multiome']
    resources:
        mem_mb=250000, runtime=180,  slurm_partition='quick'
    output:
        cell_bedfile = work_dir + 'data/SPL_celltypes/{cell_type}/{cell_type}_peaks.bed'
    script:
        'scripts/MACS_to_bed.py'

rule SPL_disease_gsea:
    input:
        adata_path = work_dir+'atlas/SPL_multiome.h5mu',
        ontologies = work_dir+'input/ontologies.csv'
    output:
        cell_disease_GSEA =  work_dir+'data/SPL_celltypes/{cell_type}/GSEA_{separating_cluster}_{cell_type}_{control}_{disease}_results.csv'
    params:
        disease_param = disease_param,
        control = lambda wildcards, output: output[0].split("_")[-3],
        separating_cluster = lambda wildcards, output: output[0].split("_")[-5],
        cell_type = lambda wildcards, output: output[0].split("_")[-4],
        disease = lambda wildcards, output: output[0].split("_")[-2]
    singularity:
        envs['multiome']
    threads:
        64
    resources:
        mem_mb=500000, runtime=960,  slurm_partition='largemem'
    script:
        'scripts/rna_GSEA.py'

rule SPL_DEG:
    input:
        pseudo_rna = work_dir + 'atlas/SPL_pseudobulked_rna.h5ad'
    output:
        output_DGE_data = work_dir + 'data/SPL_celltypes/{celltype}/SPL_DGE_Dreampy_results_{celltype}_{control}_{disease}.csv'
    params:
        celltype_params = 'celltype',
        diagnosis_param = disease_param,
        control = lambda wildcards: wildcards.control,
        disease = lambda wildcards: wildcards.disease,
        sample_key=config['sample_key'],
        celltype = lambda wildcards: wildcards.celltype,
        formula = "~ Path Diag + AAD + Gender + (1|batch)"
    singularity:
        envs['multiome']
    threads:
        64
    resources:
        runtime=180, mem_mb=200000, slurm_partition='quick'
    script:
        'scripts/rna_DEG.py'

"""========================================================================="""
"""                                STL portion                              """
"""========================================================================="""
rule STL_atac_fragment_pseudobulk:
    input:
        merged_rna_anndata = work_dir+'atlas/08_multiome.h5mu',
        merged_atac_anndata = work_dir + 'atlas/02_concat_atac.h5ad',
        fragment_file=expand(
            data_dir+'batch{batch}/cellranger/{sample}-ARC/outs/atac_fragments.tsv.gz',
            zip,
            batch=STL_batches,
            sample=STL_samples
            )
    output:
        pseudo_fragment_files = work_dir + 'data/STL_celltypes/{cell_type}/{cell_type}_fragments.bed'
    params:
        pseudobulk_param = 'celltype',
        samples=STL_samples,
        sample_param_name = sample_key,
        cell_type = lambda wildcards, output: output[0].split("/")[-2]
    singularity:
        envs['multiome']
    threads:
        32
    resources:
        runtime=240, mem_mb=1000000, slurm_partition='largemem' 
    script:
        'scripts/atac_fragment_pseudobulk.py'

rule STL_atac_celltype_call_peaks:
    input:
        pseudo_fragment_files = work_dir + 'data/STL_celltypes/{cell_type}/{cell_type}_fragments.bed'
    output: 
        xls = work_dir + "data/STL_celltypes/{cell_type}/{cell_type}_peaks.xls",
        narrow_peak = work_dir + "data/STL_celltypes/{cell_type}/{cell_type}_peaks.narrowPeak"
    params:
        out_dir = work_dir + "data/STL_celltypes/{cell_type}"
    resources:
        mem_mb=200000, runtime=2880
    singularity:
        envs['multiome']
    shell:
        "macs3 callpeak --treatment {input.pseudo_fragment_files} --name {wildcards.cell_type} --outdir {params.out_dir} --format BEDPE --gsize hs --qvalue 0.001 --nomodel --shift 73 --extsize 146 --keep-dup all"

rule STL_create_bigwig:
    input:
        pseudo_fragment_file = work_dir + 'data/STL_celltypes/{cell_type}/{cell_type}_fragments.bed',
        genome_length = genome_length
    output:
        celltype_bigwig = work_dir + 'data/STL_celltypes/{cell_type}/{cell_type}_bigwig.bw',
        celltype_normalized_bigwig = work_dir + 'data/STL_celltypes/{cell_type}/{cell_type}_normalized_bigwig.bw'
    resources:
        mem_mb=3000000, runtime=960,  slurm_partition='largemem'
    threads:
        16
    singularity:
        envs['multiome']
    script:
        'scripts/atac_bigwig.py'

rule STL_celltype_bed:
    input:
        xls = work_dir + "data/STL_celltypes/{cell_type}/{cell_type}_peaks.xls",
        blacklist = work_dir + 'input/hg38-blacklist.bed'
    singularity:
        envs['multiome']
    resources:
        mem_mb=250000, runtime=180,  slurm_partition='quick'
    output:
        cell_bedfile = work_dir + 'data/STL_celltypes/{cell_type}/{cell_type}_peaks.bed'
    script:
        'scripts/MACS_to_bed.py'

rule STL_disease_gsea:
    input:
        adata_path = work_dir+'atlas/STL_multiome.h5mu',
        ontologies = work_dir+'input/ontologies.csv'
    output:
        cell_disease_GSEA =  work_dir+'data/STL_celltypes/{cell_type}/GSEA_{separating_cluster}_{cell_type}_{control}_{disease}_results.csv'
    params:
        disease_param = disease_param,
        control = lambda wildcards, output: output[0].split("_")[-3],
        separating_cluster = lambda wildcards, output: output[0].split("_")[-5],
        cell_type = lambda wildcards, output: output[0].split("_")[-4],
        disease = lambda wildcards, output: output[0].split("_")[-2]
    singularity:
        envs['multiome']
    threads:
        64
    resources:
        mem_mb=500000, runtime=960,  slurm_partition='largemem'
    script:
        'scripts/rna_GSEA.py'

rule STL_rna_pseudobulk:
    input:
        mdata = work_dir + '/atlas/08_multiome.h5mu'
    output:
        pseudo_rna = work_dir+'atlas/STL_pseudobulked_rna.h5ad',
        region_mdata = work_dir+'atlas/STL_multiome.h5mu'
    params:
        sample_key = config['sample_key'],
        separating_cluster = 'celltype',
        region = 'Superior Temporal',
        region_param = 'Brain region',
        min_cells = 10
    singularity:
        envs['multiome']
    resources:
        runtime=240, mem_mb=1000000, slurm_partition='largemem' 
    script:
        'scripts/rna_pseudobulk.py'

rule STL_atac_pseudobulk:
    input:
        mdata = work_dir + '/atlas/08_multiome.h5mu'
    output:
        pseudo_atac = work_dir+'atlas/STL_pseudobulked_atac.h5ad'
    params:
        sample_key = config['sample_key'],
        separating_cluster = 'celltype',
        region = 'Superior Temporal',
        region_param = 'Brain region',
        min_cells = 10
    singularity:
        envs['multiome']
    resources:
        runtime=240, mem_mb=1000000, slurm_partition='largemem' 
    script:
        'scripts/atac_pseudobulk.py'

rule STL_chromvar_pseudobulk:
    input:
        mdata = work_dir + '/atlas/08_multiome.h5mu'
    output:
        pseudobulk_chromvar = work_dir+'atlas/STL_pseudobulked_chromvar.h5ad'
    params:
        sample_key = config['sample_key'],
        region = 'Superior Temporal',
        region_param = 'Brain region',
        separating_cluster = 'celltype'
    singularity:
        envs['multiome']
    resources:
        runtime=240, mem_mb=1000000, slurm_partition='largemem' 
    script:
        'scripts/chromvar_pseudobulk.py'

rule STL_DEG:
    input:
        pseudo_rna = work_dir + 'atlas/STL_pseudobulked_rna.h5ad'
    output:
        output_DGE_data = work_dir + 'data/STL_celltypes/{celltype}/STL_DGE_Dreampy_results_{celltype}_{control}_{disease}.csv'
    params:
        celltype_params = 'celltype',
        diagnosis_param = disease_param,
        control = lambda wildcards: wildcards.control,
        disease = lambda wildcards: wildcards.disease,
        sample_key=config['sample_key'],
        celltype = lambda wildcards: wildcards.celltype,
        formula = "~ Path Diag + AAD + Gender + (1|batch)"
    singularity:
        envs['multiome']
    threads:
        64
    resources:
        runtime=180, mem_mb=200000, slurm_partition='quick'
    script:
        'scripts/rna_DEG.py'