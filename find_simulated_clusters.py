#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 30 18:09:16 2026

@author: amartinez
"""

import sys
sys.path.append("/Users/amartinez/Desktop/pythons_imports/")
import numpy as np
from astropy import units as u
from astropy.time import Time
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
import sys
from matplotlib import rcParams
from astroquery.gaia import Gaia
import IPython
import os
import cluster_finder

from filters import filter_gaia_data
import Polywarp as pw
import skimage as ski
from astropy.table import Table
from compare_lists import compare_lists
from astropy.stats import sigma_clip
from alignator_gaia import alig_gaia
from astropy.table import unique
from filters import filter_hst_data
from astropy.modeling.models import Polynomial2D
from astropy.modeling.fitting import LinearLSQFitter
from astropy.modeling import models, fitting
from astropy.coordinates import search_around_sky
from collections import Counter
from sys import exit as stop
from astropy.coordinates import Longitude
from astropy.io import fits
from astropy.wcs import WCS
from pyplots import plot_two_hists_sigma
from pyplots import plot_two_pm_hists
from alignator_looping import alg_loop
from ds9_region import region_vectors
from ds9_region import region
from matplotlib.colors import LogNorm
import cluster_finder
from hst_irZP import get_vegazp
import astroalign as aa
from pyplots import plot_two_hists_sigma
from pyplots import sig_cl
from glob import glob
from astropy.visualization import ImageNormalize, PercentileInterval, AsinhStretch,LogStretch
import astropy.coordinates as ap_coor

sizf = 20
plt.rcParams.update({'font.size':sizf,
                     'axes.labelsize': sizf,
                     'axes.titlesize': sizf,
                     'xtick.labelsize': 12,
                     'ytick.labelsize': 12})
# %%
folder = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/Carmen/G028_catalogos_ciegos_DBSCAN/'
found = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/Carmen/G028_catalogos_ciegos_DBSCAN/found/'
catls = ['G028_20261125_50M.csv',"G028_20261125_500M.csv",'G028_20261126_50M.csv','G028_20261126_500M.csv','G028_20261127_50M.csv','G028_20261127_500M.csv']


for cid in range(len(catls)):
    cat = Table.read(folder + catls[cid], format = 'ascii.csv' )
    cat['dbscan'] = 0
    
    fig, (ax,ax2,ax3) = plt.subplots(1,3, figsize =(21,7))
    # fig, ax = plt.subplots(1,1)
    ax.hexbin(cat['ra'], cat['dec'], norm = LogNorm())
    ax.set(xlabel = 'RA', ylabel = 'Dec',)
    ax2.hexbin(cat['pm_x'], cat['pm_y'], norm = LogNorm())
    ax2.set(xlabel = 'pm_x', ylabel = 'pm_y',)
    ax3.hexbin(cat['H'] - cat['J'], cat['H'], norm = LogNorm())
    ax3.set(xlabel = '[H]', ylabel = '[J]')
    ax3.invert_yaxis()
    fig.tight_layout()
    
    
    modes = ['pm_xy_color']
    # modes = ['pm_xy']
    knn = 10
    gen_sim = 'kernnel'
    sim_lim ='minimun'
    # sim_lim ='mean'
    
    cat['ra'] = cat['ra']*u.deg
    cat['dec'] = cat['dec']*u.deg
    
    clus_dic = cluster_finder.finder(cat, 'pm_x', 'pm_y',
                                 'ra', 'dec', 
                                 'ra', 'dec',
                                 modes[0],
                                 'J','H',
                                 knn,gen_sim,sim_lim,plotting = 1, save_reg = None)
    
    
    
    # %%
    
    
    # Extract IDs of cluster members
    clus_ids = set(clus_dic['clus_0']['id'])
    
    # Create a membership flag (1 = in cluster, 0 = not in cluster)
    cat['dbscan'] = np.array([1 if id_ in clus_ids else 0 
                                 for id_ in cat['id']], dtype=int)
    
    
    fig, ax = plt.subplots(1,1)
    ax.set_title(f'DBSCAN_{catls[cid]}')
    clusf = cat['dbscan'] == 1
    ax.scatter(cat['ra'], cat['dec'])
    ax.scatter(cat['ra'][clusf], cat['dec'][clusf])
    ax.axis('equal')
        
    cat.write(found + f'DBSCAN_{catls[cid]}', format = 'ascii', overwrite = True)
        
    
    
    
    
    


