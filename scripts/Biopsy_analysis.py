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
import gc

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
sdata = sd.read_zarr('data/final/TMA25_001.zarr/')

## subset sdata on adata
adata = sdata.tables["table"]

## Subset on biopsies and controls
adata_subset = adata[adata.obs["sample_type"].isin(["biopt", "control"])].copy()
adata_subset.obs['TMA'] = 'TMA25_001'

del adata
del sdata
gc.collect()

## Read in next adata
sdata_new = sd.read_zarr('data/final/TMA25_002.zarr/')

## subset sdata on adata
adata_new = sdata_new.tables["table"]

## Subset on biopsies and controls
adata_subset_new = adata_new[adata_new.obs["sample_type"].isin(["biopt", "control"])].copy()
adata_subset_new.obs['TMA'] = 'TMA25_002'

## Concatenate
adata_subset = adata_subset.concatenate(
    adata_subset_new,
    join="outer",   # keeps union of genes
    batch_key="batch",
    batch_categories=["old", "new"]
)
adata_subset.obs.drop(columns=["batch"], inplace=True)

del adata_new
del sdata_new
del adata_subset_new
gc.collect()

## Read in next adata
sdata_new = sd.read_zarr('data/final/TMA25_004.zarr/')

## subset sdata on adata
adata_new = sdata_new.tables["table"]

## Subset on biopsies and controls
adata_subset_new = adata_new[adata_new.obs["sample_type"].isin(["biopt", "-"])].copy()
adata_subset_new.obs['TMA'] = 'TMA25_004'
adata_subset_new.obs.loc[adata_subset_new.obs.pt_id.isna(),'pt_id'] = '-'
adata_subset_new.obs['disease_stage'] = adata_subset_new.obs['disease_stage'].cat.add_categories(['Control'])
adata_subset_new.obs.loc[adata_subset_new.obs.disease_stage.isna(),'disease_stage'] = 'Control'

## Concatenate
adata_subset = adata_subset.concatenate(
    adata_subset_new,
    join="outer",   # keeps union of genes
    batch_key="batch",
    batch_categories=["old", "new"]
)
adata_subset.obs.drop(columns=["batch"], inplace=True)

del adata_new
del sdata_new
del adata_subset_new
gc.collect()

## Adjust pt ids to string as otherwise it is not saveable
adata_subset.obs['pt_id'] = adata_subset.obs["pt_id"].astype('string')

## Save adata with biopsies and controls
adata_subset.write('data/final/biopsies/adata_biopsies.h5ad')

#-------------------------------------------------------------------------------
# 2.1 Calculate fractions per t-number
#-------------------------------------------------------------------------------
## Read adata if starting from here
#adata_subset = sc.read_h5ad('data/final/biopsies/adata_biopsies.h5ad')

adata_biopsies = adata_subset[adata_subset.obs.sample_type == 'biopt',:]

del(adata_sample)
for t_number in adata_biopsies.obs['T-nummer'].unique().dropna():
    adata_temp = adata_biopsies[adata_biopsies.obs['T-nummer'] == t_number, :]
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
adata_sample.obs["disease_stage"] = adata_sample.obs["disease_stage"].replace("Unknown", "Unresectable")

adata_sample.obs[['T-nummer', 'pt_id', 'disease_stage', 'sample_type']]

## Total: 26 biopten of which 8 with paired resection, 13 unresectable, 5 metastatic (1 paired)

#-------------------------------------------------------------------------------
# 3.1 Do fraction analysis
#-------------------------------------------------------------------------------
## Plot fractions per disease stage
fraction_columns = [s + '_fraction' for s in adata_biopsies.obs.celltype.unique().to_list()]

df = adata_sample.obs[fraction_columns + ["disease_stage"]]

# Remove '_fraction' from column names for cleaner plotting
df.rename(columns={col: col.replace("_fraction", "") for col in fraction_columns}, inplace=True)

## Fill NAs with 0
df[adata_biopsies.obs.celltype.unique().to_list()] = df[adata_biopsies.obs.celltype.unique().to_list()].fillna(0)

## Export fractions for plotting script
df.to_csv('data/final/biopsies/biopsy_fractions.csv')

#-------------------------------------------------------------------------------
# 3.2 Do Expression analysis
#-------------------------------------------------------------------------------
adata_subset.obs["disease_stage"] = adata_subset.obs["disease_stage"].replace("Unknown", "Unresectable")
adata_subset.obs["disease_stage"] = adata_subset.obs["disease_stage"].replace("-", "Control")

## Adjust control names to T-nummer + 'control'
mask = adata_subset.obs['pt_id'] == '-'
new_names= [s + '-control' for s in adata_subset.obs.loc[mask, 'TMA']]
adata_subset.obs['pt_id'] = adata_subset.obs['pt_id'].cat.add_categories(set(new_names))
adata_subset.obs['pt_id'] = adata_subset.obs['pt_id'].cat.remove_categories('-')

# Assign the new values
adata_subset.obs.loc[mask, 'pt_id'] = new_names

## plot per cell type the expression of all cells over all disease_stages (including controls)
for ct in adata_subset.obs.celltype.unique().to_list():
  ## subset on ct
  adata_subset_ct = adata_subset[adata_subset.obs.celltype == ct]
  
  ## pseudobulk adata
  adata_agg = sc.get.aggregate(adata_subset_ct, layer = 'counts', by='pt_id', func='sum')
  adata_agg.X = adata_agg.layers['sum']
  
  ## Readd .obs
  adata_agg.obs = adata_agg.obs.merge(adata_subset.obs.drop_duplicates('pt_id'), on = 'pt_id', how = 'inner')
  
  ## Renormalize
  sc.pp.normalize_total(adata_agg, inplace=True, target_sum = 100)
  sc.pp.log1p(adata_agg)
  sc.pp.scale(adata_agg)
  
  ## Recalculate UMAP and all steps before
  sc.pp.pca(adata_agg)
  # sc.pp.neighbors(adata_agg, n_neighbors = 5)
  # 
  # ## Calculate PAGA
  # sc.tl.paga(adata_agg, groups = 'disease_stage')
  # sc.pl.paga(adata_agg, show = False)
  #         
  # ## Calculate UMAP with PAGA init
  # sc.tl.umap(adata_agg, init_pos = 'paga')
  # sc.pl.umap(
  #     adata_agg,
  #     color= 'disease_stage', size = 1000, show = False)
  sc.pl.pca(adata_agg, color = 'disease_stage', size = 1000, show = False)
  # Get variance explained
  var = adata_agg.uns['pca']['variance_ratio'] * 100
  plt.xlabel(f"PC1 ({var[0]:.1f}%)")
  plt.ylabel(f"PC2 ({var[1]:.1f}%)")
  plt.subplots_adjust(right = 0.77)
  plt.title(ct)
  plt.savefig('plots/final/biopsies/ct_specific_PCAs_pseudobulks/' + ct + '_vs_disease_stage.pdf')


## Now without control as they dominate PC1
adata_subset_filtered = adata_subset[adata_subset.obs.disease_stage != 'Control']

## plot per cell type the expression of all cells over all disease_stages
for ct in adata_subset_filtered.obs.celltype.unique().to_list():
  ## subset on ct
  adata_subset_filtered_ct = adata_subset_filtered[adata_subset_filtered.obs.celltype == ct]
  
  ## pseudobulk adata
  adata_agg = sc.get.aggregate(adata_subset_filtered_ct, layer = 'counts', by='pt_id', func='sum')
  adata_agg.X = adata_agg.layers['sum']
  
  ## Readd .obs
  adata_agg.obs = adata_agg.obs.merge(adata_subset.obs.drop_duplicates('pt_id'), on = 'pt_id', how = 'inner')
  
  ## Renormalize
  sc.pp.normalize_total(adata_agg, inplace=True, target_sum = 100)
  sc.pp.log1p(adata_agg)
  sc.pp.scale(adata_agg)
  
  ## Recalculate UMAP and all steps before
  sc.pp.pca(adata_agg)
  # sc.pp.neighbors(adata_agg, n_neighbors = 5)
  # 
  # ## Calculate PAGA
  # sc.tl.paga(adata_agg, groups = 'disease_stage')
  # sc.pl.paga(adata_agg, show = False)
  #         
  # ## Calculate UMAP with PAGA init
  # sc.tl.umap(adata_agg, init_pos = 'paga')
  # sc.pl.umap(
  #     adata_agg,
  #     color= 'disease_stage', size = 1000, show = False)
  sc.pl.pca(adata_agg, color = 'disease_stage', size = 1000, show = False)
  # Get variance explained
  var = adata_agg.uns['pca']['variance_ratio'] * 100
  plt.xlabel(f"PC1 ({var[0]:.1f}%)")
  plt.ylabel(f"PC2 ({var[1]:.1f}%)")
  plt.subplots_adjust(right = 0.77)
  plt.title(ct)
  plt.savefig('plots/final/biopsies/ct_specific_PCAs_pseudobulks_no_controls/' + ct + '_vs_disease_stage.pdf')

#-------------------------------------------------------------------------------
# 3.3 spatial analysis
#-------------------------------------------------------------------------------
## Read adata if starting from here
#adata_subset = sc.read_h5ad('data/final/biopsies/adata_biopsies.h5ad')

## Move W22-007179, W22-005292, W22-003210, T23-019962, T23-017289
mask = adata_subset.obs['T-nummer'] == 'W22-007179'
temp = adata_subset.obsm['spatial'][mask].copy()
temp[:,0] = temp[:,0] - 8000

adata_subset.obsm['spatial'][mask] = temp

mask = adata_subset.obs['T-nummer'] == 'W22-005292'
temp = adata_subset.obsm['spatial'][mask].copy()
temp[:,0] = temp[:,0] - 8000

adata_subset.obsm['spatial'][mask] = temp

mask = adata_subset.obs['T-nummer'] == 'W22-003210'
temp = adata_subset.obsm['spatial'][mask].copy()
temp[:,0] = temp[:,0] - 8000
temp[:,1] = temp[:,1] - 2000

adata_subset.obsm['spatial'][mask] = temp

mask = adata_subset.obs['T-nummer'] == 'T23-017289'
temp = adata_subset.obsm['spatial'][mask].copy()
temp[:,1] = temp[:,1] - 1000

adata_subset.obsm['spatial'][mask] = temp


mask = adata_subset.obs['T-nummer'] == 'T23-019962'
temp = adata_subset.obsm['spatial'][mask].copy()
temp[:,0] = temp[:,0] - 6000

adata_subset.obsm['spatial'][mask] = temp

mask = adata_subset.obs['T-nummer'] == 'T24-4927'
temp = adata_subset.obsm['spatial'][mask].copy()
temp[:,1] = temp[:,1] - 1000

adata_subset.obsm['spatial'][mask] = temp


## remove controls
adata_subset_biopsies = adata_subset[adata_subset.obs.sample_type == 'biopt']


## Rotate for visualization
adata_subset_biopsies = rotate_spatial(adata_subset_biopsies, angle = 270)

sq.pl.spatial_scatter(
    adata_subset_biopsies,
    library_id="spatial",
    shape=None,
    color=
    'T-nummer',
    size = 2,
    legend_loc = 'on data',
    legend_fontsize = 5
)
plt.savefig('plots/final/biopsies/t_nummers.png')

## Plot in high resolution PDF for Arantza
sq.pl.spatial_scatter(
    adata_subset_biopsies,
    library_id="spatial",
    shape=None,
    color=[
    'celltype',
    ],
    size = 1,
    figsize = (32,9)
)
plt.savefig('plots/final/biopsies/celltypes.png', dpi = 600)
