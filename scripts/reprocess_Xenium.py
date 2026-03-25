#!/usr/bin/python3
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# process_Xenium.py
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#
#
# Author: Mischa Steketee (m.f.b.steketee@amsterdamumc.nl)
#
# Usage:
#        """
#        """
#
# TODO:
# 1) 

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 0.1  Import Libraries
#--------------------------------------------------------------------------------
import spatialdata as sd
from spatialdata_io import xenium
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc
import squidpy as sq
import argparse
import os

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 1.1  Parse arguments from commandline
#--------------------------------------------------------------------------------
def parse_args():
    "Parse inputs from commandline and returns them as a Namespace object."
    parser = argparse.ArgumentParser(prog = 'python3 preprocess_Xenium.py',
        formatter_class = argparse.RawTextHelpFormatter, description =
        '  Create celltype specific signature matrices  ')
    parser.add_argument('-i', help='path to preprocessed Xenium dirs metadata file',
                        dest='input',
                        type=str)
    parser.add_argument('--input_dir', help='path to preprocessed Xenium dir',
                        dest='input_dir',
                        type=str)
    parser.add_argument('--output_dir', help='path to phenotyped output dir',
                        dest='output_dir',
                        type=str)
    parser.add_argument('-o', help='path to output phenotyped xenium dirs metadata file',
                        dest='output',
                        type=str)
    parser.add_argument('--output_plot', help='path to  quality plots',
                        dest='output_plot',
                        type=str)
    parser.add_argument('--output_umap', help='path to  quality umap',
                        dest='output_umap',
                        type=str)
    args = parser.parse_args()
    return args

args = parse_args()
#args.input_dir = 'data/compressed/TMA25_005.zarr/'

#-------------------------------------------------------------------------------
# 2.1 read Anndata object
#-------------------------------------------------------------------------------
sdata = sd.read_zarr(args.input_dir)

## subset sdata on adata
adata = sdata.tables["table"]

#-------------------------------------------------------------------------------
# 3.1 Calculate QC metrics
#-------------------------------------------------------------------------------
sc.pp.calculate_qc_metrics(adata, percent_top=(10, 20, 50, 150), inplace=True)

cprobes = (
    adata.obs["control_probe_counts"].sum() / adata.obs["total_counts"].sum() * 100
)
cwords = (
    adata.obs["control_codeword_counts"].sum() / adata.obs["total_counts"].sum() * 100
)
print(f"Negative DNA probe count % : {cprobes}")
print(f"Negative decoding count % : {cwords}")


#-------------------------------------------------------------------------------
# 3.2 Filter cell and genes
#-------------------------------------------------------------------------------
before = adata.n_obs
print(adata)
sc.pp.filter_cells(adata, min_counts=20)
sc.pp.filter_genes(adata, min_cells=5) ## No genes are filtered out like this as all genes are of high quality
print(adata)
print(str(adata.n_obs/before) + ' fraction after cell filtering')

#-------------------------------------------------------------------------------
# 3.3 Plot QC metrics after filtering and save them
#-------------------------------------------------------------------------------
fig, axs = plt.subplots(1, 4, figsize=(15, 4))

axs[0].set_title("Total transcripts per cell")
sns.histplot(
    adata.obs["total_counts"],
    kde=False,
    ax=axs[0],
)

axs[1].set_title("Unique transcripts per cell")
sns.histplot(
    adata.obs["n_genes_by_counts"],
    kde=False,
    ax=axs[1],
)


axs[2].set_title("Area of segmented cells")
sns.histplot(
    adata.obs["cell_area"],
    kde=False,
    ax=axs[2],
)

axs[3].set_title("Nucleus ratio")
sns.histplot(
    adata.obs["nucleus_area"] / adata.obs["cell_area"],
    kde=False,
    ax=axs[3],
)

## save
plt.savefig(args.output_plot)

## add nucleus ratio
adata.obs['nucleus_ratio'] = adata.obs["nucleus_area"] / adata.obs["cell_area"]
 
#-------------------------------------------------------------------------------
# 3.3 Reprocess UMAP and plot last QC metrics (according to https://www.nature.com/articles/s41592-025-02617-2)
#-------------------------------------------------------------------------------
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, inplace=True, target_sum = 100)
sc.pp.log1p(adata)
sc.pp.scale(adata)
sc.pp.pca(adata)
sc.pp.neighbors(adata, n_neighbors = 16, n_pcs = 50)
sc.tl.umap(adata)
sc.tl.louvain(adata)

## plot Quality UMAP
sc.pl.umap(
    adata,
    color=[
        "total_counts",
        "cell_area",
        "nucleus_ratio",
        "louvain",
    ],
    wspace=0.4, vmax = [2000, None, None, None],
    size =5, vmin = [None, None, 0.5, None], ncols =2, show = False
)
plt.savefig(args.output_umap)


#-------------------------------------------------------------------------------
# 4.0 save sdata with new preprocessed adata
#-------------------------------------------------------------------------------
## first change adata in sdata for preprocessed version
sdata.tables['table'] = adata

## Remove empty .zarr dir snakemake created, else it won't (over)write it
os.rmdir(args.output_dir)

## Save Xenium data in zarr obj for quick reading later
sdata.write(args.output_dir)
