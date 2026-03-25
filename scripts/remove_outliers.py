#!/usr/bin/python3
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# remove_outliers.py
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
# 1.1  read final
#--------------------------------------------------------------------------------
sdata = sd.read_zarr('data/final/TMA25_001.zarr/')

## subset sdata on adata
adata = sdata.tables["table"]

#-------------------------------------------------------------------------------
# 2.1 Calculate spatial neighbours graph
#-------------------------------------------------------------------------------
sq.gr.spatial_neighbors(adata, coord_type="generic", delaunay= True, n_neighs=50)

#-------------------------------------------------------------------------------
# 2.2 Detect lonely cell based on distance to nearest neighbors (k=50)
#-------------------------------------------------------------------------------
max_distances = adata.obsp['spatial_distances'].max(axis=0).toarray().ravel()
mean_distances = np.asarray(adata.obsp['spatial_distances'].mean(axis=0)).ravel()

p99_max = np.percentile(max_distances, 99)
p99_mean = np.percentile(mean_distances, 99)

## Add to adata
adata.obs['max_distance'] = max_distances
adata.obs['mean_distance'] = mean_distances

## Plot Histogram with max and min distances to KNN
# Create figure and subplots
fig, axes = plt.subplots(1, 2, figsize=(14, 5))

# Plot for max_distances
max_range =  10* p99_max
axes[0].hist(max_distances, bins=100, range= (0,max_range), color='skyblue', edgecolor='black', alpha=0.7)
axes[0].set_yscale('log')
axes[0].set_xlabel('Distance')
axes[0].set_ylabel('Frequency (log scale)')
axes[0].set_title('Histogram of Max Distances')
axes[0].grid(True, which='both', linestyle='--', linewidth=0.5, alpha=0.7)
axes[0].axvline(p99_max, color='red', linestyle='--', linewidth=2)
axes[0].set_xlim(left = 0, right=max_range)


# Plot for mean_distances
mean_range =  10* p99_mean
axes[1].hist(mean_distances, bins=100, range= (0,mean_range), color='salmon', edgecolor='black', alpha=0.7)
axes[1].set_yscale('log')
axes[1].set_xlabel('Distance')
axes[1].set_ylabel('Frequency (log scale)')
axes[1].set_title('Histogram of Mean Distances')
axes[1].grid(True, which='both', linestyle='--', linewidth=0.5, alpha=0.7)
axes[1].axvline(p99_mean, color='red', linestyle='--', linewidth=2)
axes[1].set_xlim(left = 0, right=mean_range)
                
# Improve layout
plt.tight_layout()
plt.savefig('plots/outlier_removal/k(50)nn_distances.pdf')

## Add lonely flag
adata.obs['lonely_flag'] = (adata.obs.max_distance > p99_max) | (adata.obs.mean_distance > p99_mean)
adata.obs.lonely_flag.value_counts()

## plot lonely cells in spatial coordinates
## Rotate for visualization
adata= rotate_spatial(adata, angle = 270)
sq.pl.spatial_scatter(
    adata,
    library_id="spatial",
    shape=None,
    color=[
    'lonely_flag',
    ],
     size = 1,
    figsize = (32,9)
)

plt.savefig('plots/outlier_removal/k(50)_lonely_cells.jpg', dpi = 300)

#-------------------------------------------------------------------------------
# 3.1 Save filtered object
#-------------------------------------------------------------------------------
