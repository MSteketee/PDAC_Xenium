#!/usr/bin/python3
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# add_sample_info.py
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
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc
import squidpy as sq
import argparse
import os
import numpy as np
import pandas as pd
import math
import anndata as ad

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
    parser.add_argument('--input_annotation', help='path to sample_assignment annotation',
                        dest='input_annotation',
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
    parser.add_argument('-o', help='path to output final xenium dirs metadata file',
                        dest='output',
                        type=str)
    parser.add_argument('--output_plot', help='path to plot of sample assignment check',
                        dest='output_plot',
                        type=str)
    args = parser.parse_args()
    return args

args = parse_args()

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 1.2  read phenotyped data
#--------------------------------------------------------------------------------
#input_dir = 'data/phenotyped/TMA25_005.zarr/'
#input_annotation = 'data/raw/TMA25_Runs/TMA25_005/TMA25-005_Xenium_annotation.csv'
#output_dir = 'data/final/TMA25_005.zarr/'
#plot = 'plots/final/TMA25_005/Sample_assignment_check.png'

sdata = sd.read_zarr(args.input_dir)

## subset sdata on adata
adata = sdata.tables["table"]

#-------------------------------------------------------------------------------
# 2.1 Add experimental info
#-------------------------------------------------------------------------------
## Add empty columns first
adata.obs['T-nummer'] = np.nan
adata.obs['sample_type'] = np.nan
adata.obs['pt_id'] = np.nan
adata.obs['disease_stage'] = np.nan

annotation = pd.read_csv(args.input_annotation)
for t_number in annotation['T-nummer'].to_list():
    ## get annotation of t number
    annotation_temp = annotation[annotation['T-nummer'] == t_number]
    
    ## skip rest if core was not annotated
    if annotation_temp["xmin"].isna().all():
        continue
      
    ## Get cells associated to t-nummer
    temp_xmin = float(annotation_temp.xmin)
    temp_xmax = float(annotation_temp.xmax)
    temp_ymin = float(annotation_temp.ymin)
    temp_ymax = float(annotation_temp.ymax)
    
    ## note ymin ymax are flipped as xenium measure from top to bottom but also from left to right
    cells_bool = (adata.obsm['spatial'][:,0]> temp_xmin) & (adata.obsm['spatial'][:,0]< temp_xmax) & (adata.obsm['spatial'][:,1]< temp_ymin) & (adata.obsm['spatial'][:,1]> temp_ymax)
    
    ## add annotation information to relevant cells
    adata.obs.loc[cells_bool, 'T-nummer'] = annotation_temp['T-nummer'].item()
    adata.obs.loc[cells_bool, 'sample_type'] = annotation_temp['sample_type'].item()
    adata.obs.loc[cells_bool, 'pt_id'] = annotation_temp['pt_id'].item()
    adata.obs.loc[cells_bool, 'disease_stage'] = annotation_temp['disease_stage'].item()

#-------------------------------------------------------------------------------
# 2.3 Visualize cell types and check if T_number assigning went correctly
#-------------------------------------------------------------------------------
sq.pl.spatial_scatter(
    adata,
    library_id="spatial",
    shape=None,
    color=[
    'T-nummer', 'sample_type',
    ],
    wspace=0.4,
    size = 2,
    legend_loc = 'on data',
    legend_fontsize = 5
)
plt.savefig(args.output_plot)
#-------------------------------------------------------------------------------
# 3.1 Save final object
#-------------------------------------------------------------------------------
## first change adata in sdata for preprocessed version
sdata.tables['table'] = adata

## Remove empty .zarr dir snakemake created, else it won't (over)write it
os.rmdir(args.output_dir)

## Save Xenium data in zarr obj for quick reading later
sdata.write(args.output_dir)
