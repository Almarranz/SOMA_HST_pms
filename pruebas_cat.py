#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Dec 21 18:22:31 2026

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
# import cluster_finder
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
from matplotlib.ticker import FormatStrFormatter




pruebas = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/pruebas/'

folder ='/Users/amartinez/Desktop/Projects/SOMA_HST_pm/Carmen/catalogos_old/catalogues_JH/'

cat = Table.read(folder + 'pm_G35.2-0.74N_160w_posEpo1.txt', format = 'ascii')

fig, ax = plt.subplots()
ax.scatter(cat['J']  - cat['H'], cat['H'], s =2)
ax.invert_yaxis()

fig, ax = plt.subplots()
ax.hist(cat['J'])

cat['x'] = cat['x']/0.12825 
cat['y'] = cat['y']/0.12825 

cat_J = cat['ra','dec','J', 'x', 'y']
cat_H = cat['ra','dec','H', 'x', 'y']

region(cat_J, 'ra', 'dec',
       name = f'catJ_G35.2',
       save_in = pruebas,
       wcs = 'fk5',
       color = 'cyan',
       marker = 'cross')

region(cat_J, 'x', 'y',
       name = f'catJ_G35.2_phy',
       save_in = pruebas,
       wcs = 'physical',
       color = 'cyan',
       marker = 'cross')

region(cat_H, 'ra', 'dec',
       name = f'catH_G35.2',
       save_in = pruebas,
       wcs = 'fk5',
       color = 'red',
       marker = 'cross')






















