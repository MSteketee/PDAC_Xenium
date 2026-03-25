
#+++++++++++++++++++++++++++++++++++++++ 0 PREPARE WILDCARDS AND TARGET ++++++++++++++++++++++++++++++++++++++++++++
# 0.1 Prepare wildcards and variables
data_dir = 'data/'
log_dir = 'logs/'
TMA = ['TMA25_001', 'TMA25_002', 'TMA25_004', 'TMA25_005', 'TMA24_001', 'TMA24_002']
Njob = 4

#-------------------------------------------------------------------------------------------------------------------
# 0.1 specify target rules
rule all:
    input:
        expand(data_dir + 'preprocessed/{TMA}.zarr/zmetadata', TMA = TMA),
        expand(data_dir + 'reprocessed/{TMA}.zarr/zmetadata', TMA = TMA),
        expand(data_dir + 'phenotyped/{TMA}.zarr/zmetadata', TMA = TMA),
        expand(data_dir + 'final/{TMA}.zarr/zmetadata', TMA = TMA),

#++++++++++++++++++++++++++++++++++++++++++ 1 Preprocess Xenium data +++++++++++++++++++++++++++++++++++++++++	
# 1.1 Compress Xenium data to zarr
rule compress_Xenium:
    input:
        raw_Xenium = data_dir + "raw/TMA25_Runs/{TMA}/cell_feature_matrix.h5"
    output:
        compressed_Xenium = data_dir + "compressed/{TMA}.zarr/zmetadata"
    params:
        in_dir = data_dir + "raw/TMA25_Runs/{TMA}/",
        out_dir = data_dir + "compressed/{TMA}.zarr/"
    threads: Njob
    conda:
        "envs/squidpy.yaml"
    shell:
        """
        python3 scripts/compress_Xenium.py \
        -i {input.raw_Xenium} \
        --input_dir {params.in_dir} \
        --output_dir {params.out_dir} \
        --threads {threads} \
        -o {output.compressed_Xenium} 
        """

# 1.2 Do QA
rule preprocess_Xenium:
    input:
        compressed_Xenium = data_dir + "compressed/{TMA}.zarr/zmetadata",
    output:
        preprocessed_Xenium = data_dir + "preprocessed/{TMA}.zarr/zmetadata",
        quality_plots = 'plots/preprocessing/{TMA}/Quality_plots.pdf',
        quality_UMAP = 'plots/preprocessing/{TMA}/Quality_UMAP.pdf'
    params:
        in_dir = data_dir + "compressed/{TMA}.zarr/",
        out_dir = data_dir + "preprocessed/{TMA}.zarr/"
    conda:
        "envs/squidpy.yaml"
    shell:
        """
        python3 scripts/preprocess_Xenium.py \
        -i {input.compressed_Xenium} \
        --input_dir {params.in_dir} \
        --output_dir {params.out_dir} \
        -o {output.preprocessed_Xenium} \
        --output_plot {output.quality_plots} \
        --output_umap {output.quality_UMAP} \
        """

# 1.3 Filter xenium data based on preproccesing step and reprocess
rule reprocess_Xenium:
    input:
        compressed_Xenium = data_dir + "compressed/{TMA}.zarr/zmetadata",
    output:
        reprocessed_Xenium = data_dir + "reprocessed/{TMA}.zarr/zmetadata",
        quality_plots = 'plots/reprocessed/{TMA}/Quality_plots.pdf',
        quality_UMAP = 'plots/reprocessed/{TMA}/Quality_UMAP.pdf'
    params:
        in_dir = data_dir + "compressed/{TMA}.zarr/",
        out_dir = data_dir + "reprocessed/{TMA}.zarr/"
    conda:
        "envs/squidpy.yaml"
    shell:
        """
        python3 scripts/reprocess_Xenium.py \
        -i {input.compressed_Xenium} \
        --input_dir {params.in_dir} \
        --output_dir {params.out_dir} \
        -o {output.reprocessed_Xenium} \
        --output_plot {output.quality_plots} \
        --output_umap {output.quality_UMAP} \
        """


# 1.3 Run TACCO for cell types
rule Tacco:
    input:
        reprocessed_Xenium = data_dir + "reprocessed/{TMA}.zarr/zmetadata",
        scRNAseq_atlas =  '/net/beegfs/groups/tgac/m.steketee/PDAC_scRNAseq/data/real/adata_rare_celltypes_acinar_endo_w_raw.h5ad'
    output:
        phenotyped_Xenium = data_dir + "phenotyped/{TMA}.zarr/zmetadata",
        phenotyped_umap = 'plots/tacco/{TMA}/adata_phenotyped.png'
    params:
        in_dir = data_dir + "reprocessed/{TMA}.zarr/",
        out_dir = data_dir + "phenotyped/{TMA}.zarr/"
    conda:
        "envs/tacco.yaml"
    shell:
        """
        python3 scripts/Run_tacco.py \
        -i {input.reprocessed_Xenium} \
        --input_atlas {input.scRNAseq_atlas} \
        --input_dir {params.in_dir} \
        --output_dir {params.out_dir} \
        -o {output.phenotyped_Xenium} \
        --output_plot {output.phenotyped_umap}
        """


# 1.4 Add sample info
rule Add_sample_info:
    input:
        phenotyped_Xenium = data_dir + "phenotyped/{TMA}.zarr/zmetadata",
        annotation = data_dir + 'raw/TMA25_Runs/{TMA}/{TMA}_Xenium_annotation.csv'
    output:
        final_Xenium = data_dir + "final/{TMA}.zarr/zmetadata",
        assignment_check_plot = 'plots/final/{TMA}/Sample_assignment_check.png'
    params:
        in_dir = data_dir + "phenotyped/{TMA}.zarr/",
        out_dir = data_dir + "final/{TMA}.zarr/"
    conda:
        "envs/tacco.yaml"
    shell:
        """
        python3 scripts/add_sample_info.py \
        -i {input.phenotyped_Xenium} \
        --input_annotation {input.annotation} \
        --input_dir {params.in_dir} \
        --output_dir {params.out_dir} \
        -o {output.final_Xenium} \
        --output_plot {output.assignment_check_plot} \
        """

#++++++++++++++++++++++++++++++++++++++++++ 2 Downstream analysis +++++++++++++++++++++++++++++++++++++++++	
