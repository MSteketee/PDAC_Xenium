#!/usr/bin/python3
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# Run_tacco.py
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
#
# History:
#  13-5-2025: Created
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 0.1  Import Libraries
#-------------------------------------------------------------------------------
import spatialdata as sd
import scanpy as sc
import matplotlib.pyplot as plt
import tacco as tc
from scipy.sparse import csr_matrix
import argparse
import os

def non_matched_index(l1, l2):
    l2 = set(l2)
    return [i for i, el in enumerate(l1) if el not in l2]


#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 1.1  Parse arguments from commandline
#--------------------------------------------------------------------------------
def parse_args():
    "Parse inputs from commandline and returns them as a Namespace object."
    parser = argparse.ArgumentParser(prog = 'python3 BLADE.py',
        formatter_class = argparse.RawTextHelpFormatter, description =
        '  Create celltype specific signature matrices  ')
    parser.add_argument('-i', help='path to preprocessed Xenium dirs metadata file',
                        dest='input',
                        type=str)
    parser.add_argument('--input_atlas', help='path to scRNAseq atlas',
                        dest='input_atlas',
                        type=str)
    parser.add_argument('--input_dir', help='path to preprocessed Xenium dir',
                        dest='input_dir',
                        type=str)
    parser.add_argument('--output_dir', help='path to phenotyped output dir',
                        dest='output_dir',
                        type=str)
    parser.add_argument('-threads', help='n threads to use',
                        dest='threads',
                        type=int)
    parser.add_argument('-o', help='path to output phenotyped xenium dirs metadata file',
                        dest='output',
                        type=str)
    parser.add_argument('--output_plot', help='path to plot of UMAP',
                        dest='output_plot',
                        type=str)
    args = parser.parse_args()
    return args

args = parse_args()

#-------------------------------------------------------------------------------
# 2.1 read Anndata object and celltype labelings
#-------------------------------------------------------------------------------
#args.input_dir= 'data/reprocessed/TMA25_001.zarr/'
#args.input_atlas = '/net/beegfs/groups/tgac/m.steketee/PDAC_scRNAseq/data/real/adata_rare_celltypes_w_raw.h5ad'
#args.output_plot =  'plots/tacco/TMA25_001/adata_phenotyped.pdf'
#args.output_dir = 'data/phenotyped/TMA25_001.zarr/'

sdata = sd.read_zarr(args.input_dir)

## Read atlas
adata_atlas = sc.read_h5ad(args.input_atlas)

## subset sdata on adata
adata = sdata.tables["table"]

#-------------------------------------------------------------------------------
# 3.1 Run Tacco to get labels from scRNAseq
#-------------------------------------------------------------------------------
# use raw counts for both ideally: https://github.com/simonwm/tacco/issues/2
adata_atlas = adata_atlas.raw.to_adata()
adata_atlas.layers["counts"] = adata_atlas.X.copy()

tc.tl.annotate(adata, adata_atlas, counts_location = ('layer', 'counts'), annotation_key='subtype2', result_key='celltype_major', multi_center = 10)

adata.obs['celltype'] = adata.obsm['celltype_major'].idxmax(axis=1)
adata.obs.celltype = adata.obs.celltype.astype('category')

## Remove cells with no assigned cell type by tacco
NAN_ct_id = adata.obs.loc[adata.obs.celltype.isna(),:].cell_id.to_list()

adata = adata[non_matched_index(adata.obs.cell_id.to_list(), list(NAN_ct_id)),:]

#-------------------------------------------------------------------------------
# 3.3 Recalculate UMAP initializing from celltype PAGA
#-------------------------------------------------------------------------------
## Calculate PAGA
sc.tl.paga(adata, groups = 'celltype')
sc.pl.paga(adata, show = False)
           
## Calculate UMAP with PAGA init
sc.tl.umap(adata, init_pos = 'paga')

#-------------------------------------------------------------------------------
# 3.3 Plot UMAP with cell labels
#-------------------------------------------------------------------------------
## Add nucleus ratio boolean
adata.obs['nucleus_ratio_flag'] = adata.obs.nucleus_ratio == 1
adata.obs['ILC3_flag'] = adata.obs.celltype == 'ILC3 cells'
adata.obs['Tuft_flag'] = adata.obs.celltype == 'Tuft cells'


sc.pl.umap(
    adata,
    color= ['total_counts',
            'cell_area',
            'nucleus_ratio_flag',
        "celltype"],
    vmax = [2000, None, None, None],
    show = False, size = 3, ncols = 2
)
plt.savefig(args.output_plot)

sc.pl.umap(
    adata,
    color= ['Tuft_flag',
            'ILC3_flag',
        "celltype"],
    show = False, size = 3, ncols = 2
)
plt.savefig(args.output_plot.split('.')[0] + '_rare_cells.png')

#-------------------------------------------------------------------------------
# 4.0 save sdata with new phenotyped adata
#-------------------------------------------------------------------------------
## first change adata in sdata for phenotyped version
sdata.tables['table'] = adata

## Remove empty .zarr dir snakemake created, else it won't (over)write it
os.rmdir(args.output_dir)

## del this uns as it somehow is not writeable
del adata.uns['celltype_major_mc10']

## Save Xenium data in zarr obj for quick reading later
sdata.write(args.output_dir)
