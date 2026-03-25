#!/usr/bin/python3
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# Downstream_analysis.py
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


def rotate_spatial(adata, angle=90, key="spatial"):
    """
    Rotate the spatial coordinates stored in `adata.obsm[key]`
    by 90, 180, or 270 degrees clockwise.

    Parameters
    ----------
    adata : AnnData
        AnnData object containing spatial coordinates.
    angle : int
        Rotation angle. Must be one of (90, 180, 270).
    key : str
        Key in adata.obsm where spatial coordinates are stored.
    """
    coords = adata.obsm[key].copy()
    
    if angle == 90:
        # (x, y) -> (y, -x)
        rot = np.column_stack([coords[:, 1], -coords[:, 0]])
    
    elif angle == 180:
        # (x, y) -> (-x, -y)
        rot = -coords
    
    elif angle == 270:
        # (x, y) -> (-y, x)
        rot = np.column_stack([-coords[:, 1], coords[:, 0]])
    
    else:
        raise ValueError("angle must be one of 90, 180, or 270")
    
    # Shift so all coordinates are positive
    rot -= rot.min(axis=0)
    
    adata.obsm[key] = rot
    return adata


#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 1.1  read phenotyped data
#--------------------------------------------------------------------------------
sdata = sd.read_zarr('data/phenotyped/TMA24_001.zarr/')

## subset sdata on adata
adata = sdata.tables["table"]

#-------------------------------------------------------------------------------
# 2.2 Visualize cell types and check if T_number marking went correctly
#-------------------------------------------------------------------------------
## Rotate for visualization
adata = rotate_spatial(adata, angle = 270)

sq.pl.spatial_scatter(
    adata,
    library_id="spatial",
    shape=None,
    color=[
    'celltype',
    ],
    wspace=0.4,
    size = 10
)
plt.show()


## Plot in high resolution PDF for Arantza
sq.pl.spatial_scatter(
    adata,
    library_id="spatial",
    shape=None,
    color=[
    'celltype',
    ],
    size = 1,
    figsize = (32,9)
)
plt.savefig('plots/final/TMA25_001/celltype_TMA25_001.png', dpi = 600)

## Plot in Acinar gene expression for Arantza
sq.pl.spatial_scatter(
    adata,
    library_id="spatial",
    shape=None,
    color=[
    'BCL10',
    ],
    size = 1,
    figsize = (16,9)
)
plt.savefig('plots/final/TMA25_001/BCL10_TMA25_001.png', dpi = 600)

## Plot in Endocrine gene expression for Arantza
sq.pl.spatial_scatter(
    adata,
    library_id="spatial",
    shape=None,
    color=[
    'ERO1B',
    ],
    size = 1,
    figsize = (16,9)
)
plt.savefig('plots/final/TMA25_001/ERO1B_TMA25_001.png', dpi = 600)


## Plot in SCHWANN gene expression for Arantza
sq.pl.spatial_scatter(
    adata,
    library_id="spatial",
    shape=None,
    color=[
    'GPM6B',
    ],
    size = 1,
    figsize = (16,9)
)
plt.savefig('plots/final/TMA25_001/GPM6B_TMA25_001.png', dpi = 600)


## Plot in iFB gene expression for Arantza
sq.pl.spatial_scatter(
    adata,
    library_id="spatial",
    shape=None,
    color=[
    'COL11A1',
    ],
    size = 1,
    figsize = (16,9)
)
plt.savefig('plots/final/TMA25_001/COL11A1_TMA25_001.png', dpi = 600)

## Plot in iFB gene expression for Arantza
sq.pl.spatial_scatter(
    adata,
    library_id="spatial",
    shape=None,
    color=[
    'DPT',
    ],
    size = 1,
    figsize = (16,9)
)
plt.savefig('plots/final/TMA25_001/DPT_TMA25_001.png', dpi = 600)


#-------------------------------------------------------------------------------
# 2.3 Make dotplot of some maker genes per cell type
#-------------------------------------------------------------------------------
## Create list with marker genes
markers = ['EPCAM', 'KRT18', 'KRT19', # Epithelial
           'GATA6', # Classical
           'S100A2', 'KRT17', # Basal
           'ENG',# 'PECAM1', # Endothelial
           'DCN', 'LUM', # Fibroblast
           'PTPRC', 'CD3D', 'CD3E', 'CD4', 'CD8B', #Lymphoid
           'CD19', 'MS4A1',# 'IGHA1', # B
           'IL1B', 'BCL2A1', 'CD163', 'CD68', 'CD14', #Myeloid
           'RGS5', # Pericytes
           'AVIL', 'POU2F3', 'BMX', 'EPCAM', ## Tuft
           'KIT', 'RORC', 'PTPRC', 'IL7R', 'AREG' ## ILC3
           ]

sc.pl.dotplot(adata, markers, groupby = 'celltype')
plt.show()


## Create list with tumor and stroma marker genes
markers = ['EPCAM', 'KRT18', 'KRT19', 'KRAS', 'SLPI', 'TSPAN8', 'LCN2', # Epithelial
           'GATA6', # Classical
           'LAMC2', 'S100A2', 'KRT7', 'KRT5', 'KRT6A','COL17A1', 'LY6D', 'TP63', # Basal
           'CPA1', 'CEL', 'BCL10', # Acinar
           'ERO1B', 'SLC30A8', 'CGA', # Endocrine
           'ESR2', 'GPER1'            # Estrogen receptors
           ]

sc.pl.dotplot(adata, markers, groupby = 'celltype')
plt.show()

## Create list with 2nd tumor and stroma marker genes
markers = ['EPCAM', 'KRT18', 'KRT19', 'KRAS', 'SLPI', 'TSPAN8', 'LCN2', # Epithelial
           'GATA6', # Classical
           'LAMC2', 'S100A2', 'KRT7', 'KRT5', 'KRT6A','COL17A1', 'LY6D', 'TP63', # Basal
           'DCN', 'LUM', 'FN1', # Fibro
           'TAGLN', 'RGS5',   #Pericyte
           'CRYAB', 'CDH19', 'GPM6B', # Schwann
           'COL11A1', #myFB
           'DPT', 'CXCL10'  #iFB        
           ]

sc.pl.dotplot(adata, markers, groupby = 'celltype')
plt.show()

#-------------------------------------------------------------------------------
# 3.1 Calculate fractions per t-number
#-------------------------------------------------------------------------------
del(adata_sample)
for t_number in adata.obs['T-nummer'].unique().dropna():
    adata_temp = adata[adata.obs['T-nummer'] == t_number, :]
    ## Calculate fractions per samples
    temp_fractions = adata_temp.obs.celltype.value_counts()/np.sum(adata_temp.obs.celltype.value_counts())
    total_cells_temp = adata_temp.shape[0]
    
    ## save total # of cells
    adata_temp.obs['ncells'] = total_cells_temp
    ## Keep 1 row of sample and add fractions obs
    adata_temp = adata_temp[0,:]
    for celltype in temp_fractions.index.to_list():
        adata_temp.obs[celltype + '_fraction'] = temp_fractions[celltype]
    
    ## add to adata_patient
    if 'adata_sample' in locals():
        adata_sample = ad.concat([adata_sample, adata_temp], join = 'outer')
    else:
        adata_sample = adata_temp

## Check what we have left
adata_sample.obs[['T-nummer', 'pt_id', 'disease_stage', 'sample_type']]

## TMA001: 23 resecties, 3 biopt/paired
## TMA002: 23 resectie, 5 biopt of which 3 metastatic and 2 resectable/paired
## TMA004: 18 biopsies; 3 resectable (pt23,29&30), 12 Unresectable, 2 metastatic (1 with paired biopsy), 1 unknown (either unresectable or metastatic)
## TMA005: all 31 resections, pt22-30
## Total: 77 resectie samples, 26 biopten of which 8 with paired resection, 12 unresectable, 5 metastatic (1 paired), 1 unknown

#-------------------------------------------------------------------------------
# 3.2 Plot core of highest Tuft and ILC3 fractions
#-------------------------------------------------------------------------------
## Create tuft logical
adata.obs['Tuft'] = adata.obs.celltype == 'Tuft cells'

sq.pl.spatial_scatter(
    adata[adata.obs['T-nummer'] == 'T23-10270  II 20 (block tumor 1)'],
    library_id="spatial",
    shape=None,
    color=[
    'celltype', 'Tuft'
    ],
    wspace=0.1,
    size = 10
)
plt.show()



## Create ILC3 logical
adata.obs['ILC3'] = adata.obs.celltype == 'ILC3 cells'

sq.pl.spatial_scatter(
    adata[adata.obs['T-nummer'] == 'T23-10270  II 22'],
    library_id="spatial",
    shape=None,
    color=[
    'celltype', 'ILC3'
    ],
    wspace=0.1,
    size = 10
)
plt.show()

#-------------------------------------------------------------------------------
# 3.3 Do analysis
#-------------------------------------------------------------------------------
## count biopsies/resections/paired
adata_sample.obs.sample_type.value_counts()

## Look at fractions in general
fraction_columns = [s + '_fraction' for s in adata.obs.celltype.unique().to_list()]

## Check fractions in control sample
pd.set_option('display.max_columns', None)
adata_sample.obs.loc[adata_sample.obs.sample_type == 'control',fraction_columns]


adata_sample.obs[fraction_columns].boxplot()
plt.xticks(rotation=45)
plt.show()

## look at paired fractions
paired_pts = adata_sample[adata_sample.obs.sample_type == 'biopt'].obs.pt_id.to_list()

adata_sample_paired = adata_sample[adata_sample.obs.pt_id.isin(paired_pts)]

sns.boxplot(data = adata_sample_paired.obs, x= 'sample_type', y = 'Tuft cells_fraction')
sns.swarmplot(data = adata_sample_paired.obs, x= 'sample_type', y = 'Tuft cells_fraction', hue = 'pt_id')
sns.lineplot(data = adata_sample_paired.obs, x= 'sample_type', y = 'Tuft cells_fraction', units = 'pt_id', estimator = None, hue = 'pt_id')
plt.show()
