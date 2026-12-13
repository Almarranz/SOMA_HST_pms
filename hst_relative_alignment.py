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

# %%plotting parametres
from matplotlib import rc
from matplotlib import rcParams

# plt.rcParams["mathtext.fontset"] = 'dejavuserif'
# rc('font',**{'family':'serif','serif':['Palatino']})
# plt.rcParams.update({'figure.max_open_warning': 0})# a warniing for matplot lib pop up because so many plots, this turining it of
# # Enable automatic plotting mode
# IPython.get_ipython().run_line_magic('matplotlib', 'auto')
# # IPython.get_ipython().run_line_magic('matplotlib', 'inline')


folder = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/SOMA_HST_pms_variability/'
# results = ''
# zone = 'G032.03+00.05'
# zone = 'G028.20-00.05'
zones = [ 'AFGL5180','G028.20-00.05', 'G032.03+00.05', 'G339.88-01.26', 'G35.2-0.74N','IRAS07299-1651', 'IRAS16562-3959']
# all_zones = [ 'AFGL5180','G028.20-00.05', 'G032.03+00.05', 'G339.88-01.26', 'G35.2-0.74N','IRAS07299-1651', 'IRAS16562-3959']

band_ls = ['160w']

# =============================================================================
# Matching Lists
# =============================================================================
matching_lists = 1#!!! If you want to use matched lists with two different magnitudes make it 1 (see hst_filter_matching.py)
# matching_lists = 0#!!! If you want to use matched lists with two different magnitudes make it 1 (see hst_filter_matching.py)
# matching_band = 'Paβ'
matching_band = 'J'#!!!


twomass_comp = 0
# =============================================================================
# GAIA PARAMETERS
# =============================================================================
radius = 500*u.arcsec
max_sep = 50*u.mas
mag_gaia = [10,20]
e_pm_gaia = 0.3
e_pos_gaia = 1
# dataR = 3
dataR = 4
# =============================================================================
# HST observation
# =============================================================================

pixSca = 0.12825 #arcsec/pixel
# pixSca = 0.00001 #arcsec/pixel#

e_pos_cat  = 1# in arcsec. The position errors from starfinder lists are largely overstatimated!!!

# red_techn = 'Original'#!!! Reduced using the low SNR psf from Rainer original scripts
red_techn = 'other'#!!!
# =============================================================================
# Aligment paremeters
# =============================================================================
# pre_transf = 'polynomial'
pre_transf = None

# transf = 'polynomial'
# transf = 'affine' # Transformation before loopings
transf = 'similarity'
order_trans = 1
align_loop = 'yes'
# align_loop = 'no'
align = 'Polywarp'
max_deg = 3# If this is <2 it does not enter the alignment loop. 
max_loop = 5
# gaia_clipping = 'one_one'# Clipp the Gaia outlayer one by one
gaia_clipping = 'all'# Clipp the Gaia outlayer all at once
centered_in = 1
destination = 1
sig_cl_H = 3#!!!
# sig_cl_H = 20 #!!!
d_fa = 50*u.mas
align_by = 'Polywarp'#!!!
# align_by = '2DPoly'#!!!
f_mode = 'W' # f_mode only useful for 2Dpoly
# f_mode = 'WnC'
# f_mode = 'NW'
# f_mode = 'NWnC'
# =============================================================================
# GRID PARAMS
# =============================================================================
grid_s = None
# grid_s = 2# si1ce of the grid cell in arcsec 
grid_Hmin = 12
grid_Hmax = 18
isolation_radius = 0.7#arcsec isolation of the grid stars 
# =============================================================================
# Proper motions param
# ===========================================================================
max_dis_pm = 0.150#in arcsec
sig_H = 3# discrd pm for stars with delta H over sig_H
e_pm_cat = 2# im mas/yr
d_pm = 150*u.mas
# =============================================================================
# CLUSTERS
# =============================================================================
# look_for_cluster = 'no'
look_for_cluster = 'yes'

# =============================================================================
# Dictionaries
# =============================================================================
cat_dic = {}
cat_full_dic = {}# full lists (before the J < 99 cut), only used for the epoch-to-epoch match
row_dic = {}# rows of the full lists that survive the cuts (J < 99, error cut)
obst_dic = {}
gaia_dic = {}
# center = SkyCoord(ra = 282.41000248, dec = -0.78212655, unit = 'degree', frame = 'icrs')


bad = []
lopping = 1
# for loop in range(1):
wloop_counter = 0
# ZP = 25 # INVENTED
sigu = 1#!!!
for zone in zones[0+sigu:1+sigu]:
# for msi, zone in enumerate(zones):
    
    mainstars = Table.read('/Users/amartinez/Desktop/Projects/SOMA_HST_pm/SOMA_HST_pms_variability/MainStarsReg/main_stars.txt', format = 'ascii')
    # mstar = mainstars[sigu]
    mstar = mainstars[mainstars['Target'] == zone]
    
    
    # =============================================================================
    # # Modeled pm
    # =============================================================================
    modpm = Table.read(folder + 'MainStarsReg/SOMA_HST_Reid_table.ecsv')
    modst = modpm[modpm['Target'] == zone]
    print(30*'ƒ')
    print(modst['pmra_model','pmdec_model'])
    print(30*'ƒ')
# for zone in zones:

    for band in band_ls:
        print(band)
        
        # zone = zones[1]
        
        if band == '160w':
            b_name = 'H'
        elif band == '110w':
            b_name = 'J'
        elif band == '128n':
            b_name = 'Paβ'
        elif band == '164N':
            b_name = 'Fe II'
    
        pruebas = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/pruebas/'
        tmp1 = f'/Users/amartinez/Desktop/Projects/SOMA_HST_pm/sf/results/{zone}/f{band}/epoch1/tmp/'
        tmp2 = f'/Users/amartinez/Desktop/Projects/SOMA_HST_pm/sf/results/{zone}/f{band}/epoch2/tmp/'
        pm_results = f'/Users/amartinez/Desktop/Projects/SOMA_HST_pm/sf/results/{zone}/f{band}/'

        for epoch in range(1,3):
            results = f'/Users/amartinez/Desktop/Projects/SOMA_HST_pm/sf/results/{zone}/f{band}/epoch{epoch}/'

            if red_techn == 'Original':
                if not matching_lists:
                    cat = Table.read(results + f'hst_{zone}_epoch{epoch}_stars_f{band}_ori.txt', format = 'ascii')
                    
                    # hst_ep2_f160w_drz_stars160w
                    # cat = Table.read(results + f'hst_ep{epoch}_f{band}_drz_stars160w_ori.txt', format = 'ascii')
                    cat['id'] = np.arange(1,len(cat)+1)
                if matching_lists:
                    # cat = Table.read(results + f'hst_{zone}_epoch{epoch}_HJ.txt', format = 'ascii')
                    cat = Table.read(results + f'hst_{zone}_epoch{epoch}_H{matching_band}_ori.txt', format = 'ascii')
                    cat['ra'].unit = 'deg'
                    cat['dec'].unit = 'deg'
                    cat['row_full'] = np.arange(len(cat))# row in the full list, used by the epoch match
                    cat_full_dic[f'cat{epoch}'] = cat
                    mask_hj = cat[f'{matching_band}'] < 99
                    cat = cat[mask_hj]
            else:
                if not matching_lists:
                    # cat = Table.read(results + f'hst_{zone}_epoch{epoch}_stars_f{band}.txt', format = 'ascii')
                    
                    # hst_ep2_f160w_drz_stars160w
                    cat = Table.read(results + f'hst_ep{epoch}_f{band}_drz_stars160w.txt', format = 'ascii')
                    cat['id'] = np.arange(1,len(cat)+1)
                if matching_lists:
                    # cat = Table.read(results + f'hst_{zone}_epoch{epoch}_HJ.txt', format = 'ascii')
                    cat = Table.read(results + f'hst_{zone}_epoch{epoch}_H{matching_band}.txt', format = 'ascii')
                    cat['ra'].unit = 'deg'
                    cat['dec'].unit = 'deg'
                    cat['row_full'] = np.arange(len(cat))# row in the full list, used by the epoch match
                    cat_full_dic[f'cat{epoch}'] = cat
                    mask_hj = cat[f'{matching_band}'] < 99
                    cat = cat[mask_hj]
                    
            pattern = folder + f"{zone}/epoch{epoch}/hst_*f{band}*"
                
            ima_name = os.path.basename(glob(pattern)[0])
            ima = fits.open(glob(pattern)[0] + f'/{ima_name}_drz.fits')
            wcs = WCS(ima[1].header)
            scale_pix = np.sqrt(ima[1].header['CD1_1']**2 + ima[1].header['CD2_1']**2 )*3600
#
            if epoch == 1:
                figI = plt.figure()
                axI = figI.add_subplot(111, projection=wcs)
                axI.set_title(f'{zone}, {red_techn}')
                normP = ImageNormalize(
                    ima[1].data,
                    interval=PercentileInterval(99.5),
                    stretch=LogStretch()
                    # stretch=AsinhStretch()
                    
                )
                axI.imshow(
                    ima[1].data,
                    origin='lower',
                    cmap='gray',
                    norm=normP
                )
                msco = SkyCoord(
                mstar['RA'],
                mstar['Dec'],
                unit=(u.hourangle, u.deg)
                )
                 
                axI.scatter(
                msco.ra.deg,
                msco.dec.deg,
                transform=axI.get_transform('world'),
                marker='o',
                s=200,
                color = 'cyan',
                facecolor = 'none',
                zorder=3,
                label = f'Ms {mstar["Target"]}'
                )
                axI.legend()
                
            
                plt.show()
                plt.close(figI)
            # plt.subplot(projection=wcs) 
            # # plt.imshow(ima[1].data, origin='lower', cmap = 'grey', norm =LogNorm(vmin =0.01, vmax = 10))  
            # plt.grid(color='white', ls='solid')
            # plt.show()
            
# %%
            

                
            # print(pixSca, scale_pix)
        # =============================================================================
        #         ZP calculation
        # =============================================================================
            mjd = ima[0].header['EXPSTART']
            ZP = get_vegazp(mjd, band = f'f{band}')
            print(ZP)
            # continue
        
            cat[f'{b_name}'] =  (-2.5*np.log10(cat['f']) + ZP).round(4)
            cat[f'd{b_name}'] = ((2.5 / np.log(10)) * (cat['sf'] / cat['f'])).round(4)
            
            if not matching_lists:
                
                if red_techn == 'Original':  
                    cat.write(results + f'calib_{zone}_EP{epoch}_f{band}_drz_sci_stars{band}_ori.txt', format = 'ascii', overwrite = True )
                else:
                    cat.write(results + f'calib_{zone}_EP{epoch}_f{band}_drz_sci_stars{band}.txt', format = 'ascii', overwrite = True )
                
                
                
                cat_rd = wcs.pixel_to_world(cat['x'], cat['y'])
                
                if epoch == 1:
                    center = SkyCoord(ra = np.mean(cat_rd.ra.value), dec = np.mean(cat_rd.dec.value),
                                      unit = 'degree', frame = 'icrs')
                
                cat['ra'] = cat_rd.ra
                cat['dec'] = cat_rd.dec
                
                
                
                cat['x'] = cat['x']+1 # This +1 is just to make the region file.
                cat['y'] = cat['y']+1
                
                cat['x0'] = cat['x'] # This +1 is just to make the region file.
                cat['y0'] = cat['y']
                
                
                
                limH = 20
                brig_m = cat[f'{b_name}'] > limH
                
                
                region(cat[brig_m], 'x', 'y',
                       name = f'Bright_{b_name}{limH}_{zone}_Ep{epoch}_stars_xy',
                       save_in = pruebas,
                       wcs = 'physical',
                       color = 'green',
                       marker = 'circulos',
                       radio = 1.3)
                region(cat, 'x', 'y',
                       name = f'{zone}_Ep{epoch}_stars_xy_0.5s',
                       save_in = pruebas,
                       wcs = 'physical',
                       color = 'cyan',
                       marker = 'cross')
                
                # stop(212)
                cat['x'] = cat['x']-1 
                cat['y'] = cat['y']-1
                
                cat['x'] = cat['x']*pixSca # These are arcsec
                cat['y'] = cat['y']*pixSca
                
                cat['sx'] = cat['sx']*pixSca # These are arcsec
                cat['sy'] = cat['sy']*pixSca
                
                cat['sxy'] = np.sqrt(cat['sx']**2 + cat['sy']**2)
                cat = cat[cat['sxy'] > 0]
# %%
            

            fig, (ax, ax2) = plt.subplots(1,2, figsize = (10,5))
            ax2.set_title(f'Epoch{epoch} ZP = {ZP: .3f}')
            ax.set_title(f'{zone} {b_name}, {red_techn}')
            h = ax.hexbin(cat[f'{b_name}'], cat['sxy'], norm = LogNorm(), label = '#stars = %.0f'%(len(cat[f'{b_name}'])))
            cbar = plt.colorbar(h, ax=ax)
            ax.set_ylabel('$\sqrt{\sigma{x}^2 + \sigma{y}^2}$ [arcsec]', fontsize = 12)
            ax.set_xlabel(f'[{b_name}]', fontsize = 12)
            # ax.axhline(e_pos_cat, ls = 'dashed', color = 'red')
            ax.legend(loc = 1)
            
            stop(377)
# %%
            

            h2 = ax2.hexbin(cat[f'{b_name}'], cat[f'd{b_name}'], norm = LogNorm(), cmap = 'inferno')
            cbar = plt.colorbar(h2, ax=ax2)
            ax2.set_ylabel(f'[d{b_name}]', fontsize = 12)
            ax2.set_xlabel(f'[{b_name}]', fontsize = 12)
            # ax2.axhline(e_pos_cat, ls = 'dashed', color = 'red')
            fig.tight_layout()
            mjd = ima[0].header['EXPSTART']   # e.g., 57610.4918468
            obst = Time(mjd, format='mjd', scale='utc')
            obst_dic[f'tyr{epoch}'] = obst.decimalyear
            
        
            cat = filter_hst_data(cat, max_e_pos = e_pos_cat)
            if 'row_full' in cat.colnames:
                row_dic[f'cat{epoch}'] = np.array(cat['row_full'])
                cat.remove_column('row_full')

            obst_dic[f't{epoch}'] = obst
            cat_dic[f'cat{epoch}'] = cat
        
        cat1 = cat_dic['cat1'] 
        cat2 = cat_dic['cat2'] 
        
        
        twomass = Table.read(pruebas + f'{zone}_2MASS.csv')
        
        fig, ax = plt.subplots(1,1)
        ax.scatter(cat1['ra'], cat1['dec'],)
        ax.scatter(twomass['ra'], twomass['dec'],)
        
        
# %%
            
        
        if twomass_comp:
            # ------------------------------------------------------------------
            # Sky coordinates
            # ------------------------------------------------------------------
            c1 = SkyCoord(ra=cat1['ra'], dec=cat1['dec'], unit='deg', frame='icrs')
            c2 = SkyCoord(ra=twomass['ra'], dec=twomass['dec'], unit='deg',
                          frame='icrs')
            
            # ------------------------------------------------------------------
            # Cross-match: nearest 2MASS source for every catalog star
            # ------------------------------------------------------------------
            idx, d2d, _ = c1.match_to_catalog_sky(c2)
            
            sep = d2d.arcsec
            max_sep = 0.5      # arcsec; 2MASS astrometry is good to ~0.1-0.2"
            
            matched = sep <= max_sep
            
            print('Catalog stars:  {0}'.format(len(cat1)))
            print('Matched:        {0}  (within {1}" )'.format(np.sum(matched), max_sep))
            
            fig, ax = plt.subplots(1,1)
            ax.set_title(red_techn)
            ax.scatter(cat1['H'][matched],cat1['H'][matched] - twomass['h_m'][idx[matched]])
            ax.axhline(np.mean(cat1['H'][matched] - twomass['h_m'][idx[matched]]), color = 'tab:orange', label = 'mean = %.2f'%(np.mean(cat1['H'][matched] - twomass['h_m'][idx[matched]])))
            ax.axhline(np.mean(cat1['H'][matched] - twomass['h_m'][idx[matched]]) + np.std(cat1['H'][matched] - twomass['h_m'][idx[matched]]), ls = 'dashed', color = 'r',label = '$\pm\sigma$ = %.2f '%( np.std(cat1['H'][matched] - twomass['h_m'][idx[matched]])))
            ax.axhline(np.mean(cat1['H'][matched] - twomass['h_m'][idx[matched]]) - np.std(cat1['H'][matched] - twomass['h_m'][idx[matched]]), ls = 'dashed', color = 'r')
            ax.legend()
        
        # ax.scatter(cat1['J'][matched],cat1['J'][matched] - twomass['j_m'][idx[matched]])
        
        # stop(452)
        # %%
        fig, ax = plt.subplots(1,1)
        ax.set_title(f'{zone} {b_name}, {red_techn}')
        ax.scatter(cat1['ra'], cat1['dec'], label = 'Ep1' )
        ax.scatter(cat2['ra'], cat2['dec'], label = 'Ep2')
        # ax.scatter(cat1['x'], cat1['y'])
        # ax.scatter(cat2['x'], cat2['y'])
        ax.axis('scaled')
        ax.legend()
        centered_in = 1
        if centered_in == 1:
            center = SkyCoord(ra = np.mean(cat1['ra']), dec = np.mean(cat1['dec']), unit = 'degree')
        elif centered_in == 2:
            center = SkyCoord(ra = np.mean(cat2['ra']), dec = np.mean(cat2['dec']), unit = 'degree')
            
        # ax.scatter(center.ra, center.dec, s = 400)
        
        cat1_rd = SkyCoord(ra = cat1['ra'], dec = cat1['dec'], unit = 'degree')
        cat2_rd = SkyCoord(ra = cat2['ra'], dec = cat2['dec'], unit = 'degree')
        
        
        
        xg_1, yg_1 = center.spherical_offsets_to(cat1_rd)
        xg_2, yg_2 = center.spherical_offsets_to(cat2_rd)
        
        tag = center.skyoffset_frame()
        
        cat1_t = cat1_rd.transform_to(tag)
        cat2_t = cat2_rd.transform_to(tag)
        
        
        cat1['xp'] = cat1_t.lon.to(u.arcsec)
        cat1['yp'] = cat1_t.lat.to(u.arcsec)
        cat2['xp'] = cat2_t.lon.to(u.arcsec)
        cat2['yp'] = cat2_t.lat.to(u.arcsec)
        
        # %%
        
        # =============================================================================
        # Epoch-to-epoch match (for the magnitude comparison and the first transform)
        # 1) Match the FULL lists. Cutting J < 99 first can remove a star's real
        #    counterpart, and the star then pairs with a faint neighbour (huge Delta H).
        # 2) Remove the bulk WCS offset between the epochs (~50 mas for G028.20-00.05)
        #    before applying max_sep; otherwise most real pairs fall outside max_sep.
        # 3) Keep mutual nearest neighbours only (one-to-one).
        # 4) Keep the pairs whose two stars are both in cat1 and cat2 (J < 99, error cut).
        # =============================================================================
        if matching_lists:
            full1, full2 = cat_full_dic['cat1'], cat_full_dic['cat2']
        else:
            full1, full2 = cat1, cat2
        full1_rd = SkyCoord(ra = full1['ra'], dec = full1['dec'], unit = 'degree')
        full2_rd = SkyCoord(ra = full2['ra'], dec = full2['dec'], unit = 'degree')

        i_nn, d_nn, _ = full1_rd.match_to_catalog_sky(full2_rd)
        near = d_nn < 0.5*u.arcsec
        dlon, dlat = full1_rd[near].spherical_offsets_to(full2_rd[i_nn[near]])
        off_lon, off_lat = np.median(dlon.to(u.mas)), np.median(dlat.to(u.mas))
        print(f'Bulk offset Ep2 - Ep1: dRA*cos(Dec) = {off_lon:.1f}, dDec = {off_lat:.1f}')
        full2_rd_sh = full2_rd.spherical_offsets_by(-off_lon, -off_lat)

        i12, d12, _ = full1_rd.match_to_catalog_sky(full2_rd_sh)
        i21, _, _ = full2_rd_sh.match_to_catalog_sky(full1_rd)
        mutual = (i21[i12] == np.arange(len(full1))) & (d12 < max_sep)
        f1_idx = np.where(mutual)[0]
        f2_idx = i12[mutual]

        if matching_lists:
            # position of each full-list row inside cat1 / cat2 (-1 = cut by J < 99 or by the error cut)
            pos1 = np.full(len(full1), -1); pos1[row_dic['cat1']] = np.arange(len(cat1))
            pos2 = np.full(len(full2), -1); pos2[row_dic['cat2']] = np.arange(len(cat2))
        else:
            pos1, pos2 = np.arange(len(cat1)), np.arange(len(cat2))
        keep = (pos1[f1_idx] >= 0) & (pos2[f2_idx] >= 0)
        idx1_clean = pos1[f1_idx[keep]]
        idx2_clean = pos2[f2_idx[keep]]
        print(f'Epoch match: {len(f1_idx)} one-to-one pairs within {max_sep}, {len(idx1_clean)} kept')

        cat1_match= cat1[idx1_clean]
        cat2_match = cat2[idx2_clean]
        
        
        diff_H = cat2_match[f'{b_name}'] - cat1_match[f'{b_name}']
        diff_dH = cat2_match[f'd{b_name}'] - cat1_match[f'd{b_name}']
        # diff_H = cat1_match[f'{b_name}'] - cat2_match[f'{b_name}']
        # diff_dH = cat1_match[f'd{b_name}'] - cat2_match[f'd{b_name}']
        
        # fig, ax = plt.subplots(1,figsize = (7,7))
        fig, (ax, ax2) = plt.subplots(1,2,figsize = (14,7))
        ax.set_title(f'{zone} {b_name}, {red_techn}')
        ax.axhline(np.mean(diff_H), color = 'tab:orange', label = f'$\Delta H$ = {np.mean(diff_H): .2f} ')
        ax.axhline(np.mean(diff_H) + np.std(diff_H), ls = 'dashed' ,color = 'r', label = f'$\pm\sigma$ = {np.std(diff_H): .2f} ')
        ax.axhline(np.mean(diff_H) - np.std(diff_H), ls = 'dashed' ,color = 'r')
        h = ax.hexbin(cat1_match[f'{b_name}'] , diff_H, norm = LogNorm())
        cbar = plt.colorbar(h, ax=ax)
        # ax.scatter(cat1_match[f'{b_name}'] , diff_H)
        ax.legend()
        ax.set_ylabel(f'$\Delta {b_name}$', fontsize = 12)
        ax.set_xlabel(f'[{b_name}]', fontsize = 12)
        
        # ax2.set_title(f'{zone} {b_name}')
        ax2.axhline(np.mean(diff_dH), color = 'tab:orange', label = f'$\Delta dH$ = {np.mean(diff_dH): .2f} ')
        ax2.axhline(np.mean(diff_dH) + np.std(diff_dH), ls = 'dashed' ,color = 'r', label = f'$\pm\sigma$ = {np.std(diff_dH): .2f} ')
        ax2.axhline(np.mean(diff_dH) - np.std(diff_dH), ls = 'dashed' ,color = 'r')
        ax2.hexbin(cat1_match[f'{b_name}'] , diff_dH, norm = LogNorm())
        # cbar = plt.colorbar(h, ax=ax)
        # ax.scatter(cat1_match[f'{b_name}'] , diff_H)
        ax2.legend()
        ax2.set_ylabel(f'$\Delta d{b_name}$', fontsize = 12)
        ax2.set_xlabel(f'[{b_name}]', fontsize = 12)
        
        
        var_m = (abs(diff_H) > 2) & (cat1_match[f'{b_name}'] < 15 ) 
        # stop(454)
        
        
        region(cat1_match[var_m], 'ra', 'dec',
                name = f'Var_{zone}_Ep1__Band{b_name}_stars_ad',
                save_in = pruebas,
                wcs = 'fk5',
                color = 'blue',
                marker = 'x',
                note = 'id')
        region(cat2_match[var_m], 'ra', 'dec',
                name = f'Var_{zone}_Ep2__Band{b_name}_stars_ad',
                save_in = pruebas,
                wcs = 'fk5',
                color = 'cyan',
                marker = 'x',
                note = 'id')
        
        # region(cat1_match[var_m], 'x0', 'y0',
        #         name = f'Var_{zone}_Ep1__Band{b_name}_stars_xy',
        #         save_in = pruebas,
        #         wcs = 'physical',
        #         color = 'blue',
        #         marker = 'cross', 
        #         note = 'H')
        
        # region(cat2_match[var_m], 'x0', 'y0',
        #         name = f'Var_{zone}_Ep2__Band{b_name}_stars_xy',
        #         save_in = pruebas,
        #         wcs = 'physical',
        #         color = 'cyan',
        #         marker = 'cross',
        #         note = 'H')
        
        
        # stop(449)
        mask_H, l_lim,h_lim = sigma_clip(diff_H, sigma=sig_cl_H, masked = True, return_bounds= True, maxiters= 50)
        
        cat2_match = cat2_match[np.logical_not(mask_H.mask)]
        cat1_match = cat1_match[np.logical_not(mask_H.mask)]
        # %%
            
        
        
        fig,(ax,ax2) = plt.subplots(1,2, figsize = (8,4))
        # ax.set_title(f'Matching starts {len(cat2_match)}')
        ax.set_title(f'{zone} {b_name}, {red_techn}')
        ax.hist(diff_H[np.logical_not(mask_H.mask)], bins = 'auto',histtype = 'step', label = f'\u2605 = {len(cat2_match)}')
        ax.hist(diff_H, bins = 'auto', color = 'grey', alpha = 0.3)
        ax.axvline(np.mean(diff_H), color = 'k', ls = 'dashed', label = '$\overline{\Delta H}$= %.2f$\pm$%.2f'%(np.mean(diff_H),np.std(diff_H)), lw = 0.5)
        ax.axvline(l_lim, ls = 'dashed', color ='r', label ='%s$\sigma$'%(sig_cl_H))
        ax.set_xlim(-1,1)
        ax2.hexbin(cat2_match[f'{b_name}'],diff_H[np.logical_not(mask_H.mask)],gridsize = (34,5), norm = LogNorm())
        ax2.set_ylim(-1,1)
        ax.axvline(h_lim, ls = 'dashed', color ='r')
        ax.set_xlabel('$\Delta H$')
        ax.legend() 
        ax2.set_xlabel(f'{b_name}')
        ax2.set_ylabel('$\Delta H$')
        fig.tight_layout()
        
        # stop(320)
# %%
        

        c1_m = np.array([cat1_match['xp'],cat1_match['yp']]).T
        c2_m = np.array([cat2_match['xp'],cat2_match['yp']]).T
        
        sig_cl_H_aligment = sig_cl_H
        if destination == 1:
            # Time lapse to move Gaia Stars.
            
            dt = (obst_dic['tyr2'] - obst_dic['tyr1'])*u.yr
            # dt = (obst_dic['tyr1'] - obst_dic['tyr2'])*u.yr
            
            p,(_,_)= aa.find_transform(c2_m,c1_m,max_control_points=100)
            
            # p = ski.transform.estimate_transform('similarity',
            #                                 g2_m, 
            #                                 g1_m)
            # 
            print("Translation: (x, y) = (%.2f, %.2f)"%(p.translation[0],p.translation[1]))
            print("Rotation: %.2f deg"%(p.rotation * 180.0/np.pi)) 
            print("Rotation: %.0f arcmin"%(p.rotation * 180.0/np.pi*60)) 
            print("Rotation: %.0f arcsec"%(p.rotation * 180.0/np.pi*3600)) 
            
            
            
            
            loop = 0
            comom_ls = []
            dic_xy = {}
            dic_Kx ={}
            dic_xy_final = {}
            
                
            cat2_xy = np.array((cat2['xp'],cat2['yp'])).T
            cat2_xyt = p(cat2_xy)
            
            s_ls = compare_lists(cat2_xyt, np.array([cat1['xp'],cat1['yp']]).T, d_fa.to(u.arcsec).value)
            print(f'Common stars after astroaling similaryty:{len(s_ls)}')
            
            cat2['xp'] = cat2_xyt[:,0]
            cat2['yp'] = cat2_xyt[:,1]

            # gns2 = alg_rel(gns2, gns1,'xp', 'yp', align_by,use_grid,max_deg = max_deg, d_m = d_m,f_mode = f_mode,grid_s = grid_s )
            # def alg_loop(gns_A, gns_B,col1, col2, align_by, max_deg, d_m,                        max_loop,  use_grid,grid_s= None, f_mode = None  ) :
            cat2 = alg_loop(cat2, cat1, 'xp', 'yp', align_by, max_deg, d_fa.to(u.arcsec).value, max_loop,sig_cl_H = sig_cl_H_aligment, 
                            grid_s = grid_s, grid_Hmin = grid_Hmin, grid_Hmax = grid_Hmax ,isolation_radius = isolation_radius,  f_mode = f_mode, mag_name = b_name, mag_lim_alig= None)
        
        
        l1_xy = np.array([cat1['xp'], cat1['yp']]).T
        l2_xy = np.array([cat2['xp'], cat2['yp']]).T
        l_12 = compare_lists(l1_xy,l2_xy,d_pm.to(u.arcsec).value)
        
        
        print(30*'*'+'\nComon stars to be use for pm calculation :%s\n'%(len(l_12))+30*'*')
        cat1_mi = cat1[l_12['ind_1']]
        cat2_mi = cat2[l_12['ind_2']]
        
        
        
        # dx = (cat1_mi['xp'].value - cat2_mi['xp'].value)*1000
        # dy = (cat1_mi['yp'].value - cat2_mi['yp'].value)*1000
        
        dx = (cat2_mi['xp'].value - cat1_mi['xp'].value)*1000
        dy = (cat2_mi['yp'].value - cat1_mi['yp'].value)*1000
        
        cat1_mi['sx'].unit = u.arcsec
        cat1_mi['sy'].unit = u.arcsec
        cat2_mi['sx'].unit = u.arcsec
        cat2_mi['sy'].unit = u.arcsec
        
        dpm_x = np.sqrt((cat2_mi['sx'].to(u.mas))**2 + (cat1_mi['sx'].to(u.mas))**2)/dt.to(u.year)
        dpm_y = np.sqrt((cat2_mi['sy'].to(u.mas))**2 + (cat1_mi['sy'].to(u.mas))**2)/dt.to(u.year)
        
        
        pm_x = (dx*u.mas)/dt.to(u.year)
        pm_y = (dy*u.mas)/dt.to(u.year)
        
        cat1_mi['pm_x']  = pm_x
        cat1_mi['pm_y']  = pm_y
        
        cat2_mi['pm_x']  = pm_x
        cat2_mi['pm_y']  = pm_y
        
        cat1_mi['dpm_x']  = dpm_x
        cat1_mi['dpm_y']  = dpm_y
        
        cat2_mi['dpm_x']  = dpm_x
        cat2_mi['dpm_y']  = dpm_y
        
        # %%
        cat2_mi = filter_hst_data(cat2_mi, max_e_pos = e_pm_cat)
        cat1_mi = filter_hst_data(cat1_mi, max_e_pos = e_pm_cat)
        
        fig, (ax,ax2) = plt.subplots(1,2, figsize = (7,3.5))
        ax.set_title(f'[{b_name}], {zone}, {red_techn}')
        ax.hist(cat1_mi['pm_x'], histtype = 'step', bins = 'auto', label = f'$\mu_{{x}} = {np.mean(cat1_mi["pm_x"]): .2f}$\n$\sigma_{{x}} = {np.std(cat1_mi["pm_x"]): .2f}$')
        ax.set_xlabel('$\mu_{x}$ [mas/yr]')
        ax.set_ylabel('#')
        ax.legend()
        ax2.hist(cat1_mi['pm_y'], histtype = 'step', bins = 'auto', label = f'$\mu_{{y}} = {np.mean(cat1_mi["pm_y"]): .2f}$\n$\sigma_{{x}} = {np.std(cat1_mi["pm_y"]): .2f}$')
        ax2.set_xlabel('$\mu_{y}$ [mas/yr]')
        ax2.legend()
        fig.tight_layout()
        
        fig, (ax,ax2) = plt.subplots(1,2, figsize = (7,3.5))
        
        ax.set_title(f'{red_techn}')
        ax.hexbin(cat1_mi['H'],cat1_mi['dpm_x'], norm = LogNorm())
        ax2.hexbin(cat1_mi['H'],cat1_mi['dpm_y'], norm = LogNorm())
        ax.set_xlabel('H')
        ax.set_ylabel('dpm_x [mas/yr]')
        ax.set_yticks(np.arange(1, 22,1))
        ax.grid()
        ax2.set_xlabel('H')
        ax2.set_ylabel('dpm_y [mas/yr]')
        
        
# %%    
        if matching_lists:
            fig, ax = plt.subplots(1,1)
            ax.set_title(f'{zone}, {red_techn}')
            ax.hexbin(cat2_mi[matching_band] - cat2_mi['H'], cat2_mi['H'], norm = LogNorm() )
            # ax.scatter(cat2_mi[matching_band] - cat2_mi['H'], cat2_mi['H'] )
            ax.invert_yaxis()
            ax.set_xlabel(f'${matching_band}-H$')
            ax.set_ylabel('$H$')
            # ax.set_xlim(0,3)
        
        
        # stop(630)
# %%
        
        if red_techn == 'Original':
            cat1_mi.write(pm_results + f'pm_{zone}_{band}_posEpo1_ori.txt', format = 'ascii', overwrite = True)
        else:
            cat1_mi.write(pm_results + f'pm_{zone}_{band}_posEpo1.txt', format = 'ascii', overwrite = True)
        
        carmen = '/Users/amartinez/Desktop/for_people/for_Carmen/SOMA_HST_catalogs/'
        cat1_mi.write(carmen + f'pm_{zone}_{band}_posEpo1.txt', format = 'ascii', overwrite = True)

# =============================================================================
#         This calculate direcction around the main star position
# =============================================================================
# =============================================================================
#         cat1co = SkyCoord(ra = cat1_mi['ra'], dec = cat1_mi['dec'], unit = 'deg')
#         
#         # idxc, group_ms, d2d, d3d = ap_coor.search_around_sky(
#         #     msco, cat1co, 10*u.arcsec)
#         sep = msco.separation(cat1co)
#         group_ms = sep < 20*u.arcsec
#         cat_ms = cat1_mi[group_ms]
#         
#         fig, ax = plt.subplots()
#         ax.scatter(cat1_mi['ra'], cat1_mi['dec'])
#         ax.scatter(cat_ms['ra'], cat_ms['dec'])
#         
#         groups = [
#         ((cat_ms['pm_x'] > 0) & (cat_ms['pm_y'] > 0), 'red',    'pp'),
#         ((cat_ms['pm_x'] > 0) & (cat_ms['pm_y'] < 0), 'blue',   'pn'),
#         ((cat_ms['pm_x'] < 0) & (cat_ms['pm_y'] > 0), 'green',  'np'),
#         ((cat_ms['pm_x'] < 0) & (cat_ms['pm_y'] < 0), 'yellow', 'nn'),
#         ]
#         
#         for mask, color, suffix in groups:
#         
#             region_vectors(
#                 table=cat_ms[mask],
#                 ra_col='ra',
#                 dec_col='dec',
#                 pmra_col='pm_x',
#                 pmdec_col='pm_y',
#                 name=f'MS_{zone}_{band}_vec_{suffix}',
#                 save_in=tmp1,
#                 color=color,
#                 wcs='fk5',
#                 scale=1,
#             width=3
#         )
# 
#         
#         # gr = 
#         for gr in range(0,4):
#             fig, ax = plt.subplots(1,1)
#             ax.hexbin(cat1_mi['J'] - cat1_mi['H'], cat1_mi['H'], cmap = 'cividis', norm = LogNorm())
#             ax.scatter(cat_ms[groups[gr][0]]['J'] - cat_ms[groups[gr][0]]['H'],cat_ms[groups[gr][0]]['H'], color =groups[gr][1] )
#             ax.invert_yaxis()
#             ax.set_xlim(0,4)
#         # stop(580)
# =============================================================================
        # %%
        # =============================================================================
        # GAIA
        # =============================================================================
        
        
        try:
            
            gaia = Table.read(pruebas  +f'gaiaDR{dataR}_{zone}_{radius.value:.0f}.ecsv', format = 'ascii.ecsv')
            # gaia = Table.read(pruebas1  + 'gaia_f1%s_f2%s_r400.ecsv'%(field_one,field_two))
            
            # gaia = Table.read('/Users/amartinez/Desktop/PhD/HAWK/GNS_1relative_SUPER/pruebas/gaia_f1D19_f216_r269.ecsv')
            print('Gaia from table')
        except:
            print('Gaia from web')
            # center = SkyCoord(l = np.mean(gns1['l']), b = np.mean(gns1['b']), unit = 'degree', frame = 'galactic').icrs
        
            # Gaia.MAIN_GAIA_TABLE = "gaiadr3.gaia_source" # Select early Data Release 3
            Gaia.MAIN_GAIA_TABLE = f"gaiadr{dataR}.gaia_source" # Select early Data Release 3
            Gaia.ROW_LIMIT = -1  # it not especifty, Default rows are limited to 50. 
            # j = Gaia.cone_search_async(center, radius = abs(radius))
            j = Gaia.cone_search_async(center, radius = radius)
            gaia = j.get_results()
            os.makedirs(pruebas, exist_ok=True)
            gaia.write(pruebas  + f'gaiaDR{dataR}_{zone}_{radius.value:.0f}.ecsv', format = 'ascii.ecsv', overwrite = True)
            gaia = Table.read(pruebas  +f'gaiaDR{dataR}_{zone}_{radius.value:.0f}.ecsv', format = 'ascii.ecsv')
        
        gaia = filter_gaia_data(
            gaia_table=gaia,
            astrometric_params_solved=31,
            duplicated_source= False,
            parallax_over_error_min=-10,
            astrometric_excess_noise_sig_max=2,
            phot_g_mean_mag_min = mag_gaia[1],
            phot_g_mean_mag_max = mag_gaia[0],
            pm_min=None,
            pmra_error_max= e_pm_gaia,
            pmdec_error_max= e_pm_gaia,
            ra_error_max= e_pos_gaia,
            dec_error_max= e_pos_gaia,
            ruwe = 1.4,
            # Gaia DR4 only (ignored for DR3):
            unreliable_astrometry = False,
            blended_max = 0,
            )
        
    
        gaia['id'] = np.arange(len(gaia))
        
        gaia.sort('phot_g_mean_mag')
        gfig, (gax, gax2) = plt.subplots(1,2)
        gax.scatter(gaia['phot_g_mean_mag'],gaia['pmra_error'],color = 'k')
        gax.scatter(gaia['phot_g_mean_mag'],gaia['pmdec_error'], color = 'grey')
        # gax2.scatter(gaia['phot_g_mean_mag'],gaia['ra_error'],color = 'k')
        # gax2.scatter(gaia['phot_g_mean_mag'],gaia['dec_error'],color = 'grey')
        gax.set_ylabel('$\sigma \mu$')
        gax2.set_ylabel('$\sigma \mu (gns)$')
        gax.set_xlabel('[G]')
        gax2.set_xlabel(f'[{b_name}]')
        gfig.tight_layout()
        
        # %%
        fig, ax = plt.subplots(1,1)
        ax.scatter(cat1_mi['ra'], cat1_mi['dec'], label = 'HST',s =1 )
        ax.scatter(gaia['ra'], gaia['dec'],zorder = 2, label = 'Gaia', s =1 )
        ax.legend()
        # stop()
        
        
        
        
        gaia_rd = SkyCoord(ra = gaia['ra'], dec = gaia['dec'],
                           pm_ra_cosdec = gaia['pmra'],
                           pm_dec = gaia['pmdec'], 
                           frame = 'icrs', obstime = 'J2016')
        
        gaia_rdt = gaia_rd.apply_space_motion(new_obstime = Time(obst_dic['tyr1'], format='decimalyear'))
        
        
        gaia['ra1'] = gaia_rdt.ra
        gaia['dec1'] = gaia_rdt.dec
        
        xp_g, yp_g = center.spherical_offsets_to(gaia_rdt.frame)
        
        gaia['x'] = xp_g.to(u.arcsec) 
        gaia['y'] = yp_g.to(u.arcsec) 
        
        # This proyect Gaia proper motions on the same tangentical plas of that of the proyected x,y coordenates
        offset_frame = center.skyoffset_frame()
        
        c_proj = gaia_rdt.transform_to(offset_frame)
        
        # Step 3: Extract Gaia PM in tangent plane (same as your XY frame, in mas/yr)
        pm_x_gaia = c_proj.pm_lon_coslat  # mas/yr
        pm_y_gaia = c_proj.pm_lat        # mas/yr
        
        gaia['pm_x'] = pm_x_gaia
        gaia['pm_y'] = pm_y_gaia
        # gaia['pm_x'] = pm_x_gaia*-1
        # gaia['pm_y'] = pm_y_gaia*-1
        
        gaia_c = SkyCoord(ra = gaia['ra1'], dec = gaia['dec1'], frame = 'icrs')
        cat_c = SkyCoord(ra = cat1_mi['ra'], dec = cat1_mi['dec'], frame = 'icrs')
        
        idx, d2d, _ = gaia_c.match_to_catalog_sky(cat_c, nthneighbor=1)
        match_mask = d2d < max_sep
        gaia_m = gaia[match_mask]
        cat_m = cat1_mi[idx[match_mask]]
        print(40*'+')
        unicos = unique(cat_m, keep = 'first')
        print(len(cat_m),len(unicos))
        print(40*'+')
        
        
        
        fig, (ax, ax1, ax2) = plt.subplots(1,3, figsize = (15,5))
        
        # ax.scatter(gns_w[::100], gns_cat['b'][::100], alpha =0.1, color = 'k')
        # ax.scatter(ga_w, gaia['b'], label = 'Gaia', s= 10)
        ax.set_title(f'{zone} {b_name}, {red_techn}')
        ax.set_title(f'Matches = {len(cat_m)}\nMin dist = {max_sep} ')
        ax.scatter(cat1_mi['ra'], cat1_mi['dec'])
        ax.scatter(gaia_m['ra'], gaia_m['dec'],s =10, label = 'Gaia Match')
        ax.set_xlabel('RA')
        ax.set_ylabel('Dec')
        ax.legend()
        
        
        # diff_pmx_all = gaia_m['pmra'] - cat_m['pm_x']
        # diff_pmy_all = gaia_m['pmdec'] - cat_m['pm_y']
        diff_pmx_all = gaia_m['pm_x'] - cat_m['pm_x']
        diff_pmy_all = gaia_m['pm_y'] - cat_m['pm_y']
        
        
        mask, l = sig_cl(diff_pmx_all, diff_pmy_all, 3)
        
        diff_pmx = diff_pmx_all[mask]
        diff_pmy = diff_pmy_all[mask]
        
        # %%
        
        rcParams.update({
        "figure.figsize": (10, 5),
        "font.size": 18,
        "axes.labelsize": 18,
        "xtick.labelsize": 16,
        "ytick.labelsize": 16,
        "legend.fontsize": 12
    })
        

        
        fig, (ax, ax2) = plt.subplots(1,2)
        # ax.set_title(f'{zone} {b_name}, {re1d_techn}')
        # ax2.set_title(f'GaiaDR{dataR} = {len(diff_pmx_all)}')
        # ax.hist(diff_pmx_all, bins = 'auto', color = 'gray',alpha = 0.3)
        # ax2.hist(diff_pmy_all, bins = 'auto', color = 'gray',alpha = 0.3)
        ax.hist(diff_pmx, histtype = 'step', lw = 2,label = f'$\Delta\overline{{\mu}}_{{x}} = {np.mean(diff_pmx): .2f}$\n$\sigma_{{x}} = {np.std(diff_pmx): .2f}$')
        ax2.hist(diff_pmy, histtype = 'step', lw = 2, label = f'$\Delta\overline{{\mu}}_{{y}} = {np.mean(diff_pmy): .2f}$\n$\sigma_{{x}} = {np.std(diff_pmy): .2f}$')
        ax.set(xlabel = '$\Delta \mu_{xp}$ [mas/yr]', ylabel = '#stars')
        ax2.set_xlabel('$\Delta \mu_{yp}$ [mas/yr]')
        # ax.axvline(l[0], ls = 'dashed', color = 'r', label = '3$\sigma$')
        # ax.axvline(l[1], ls = 'dashed', color = 'r')
        # ax2.axvline(l[2], ls = 'dashed', color = 'r')
        # ax2.axvline(l[3], ls = 'dashed', color = 'r')
        limx = ax.get_xlim()
        limx2 = ax2.get_xlim()
        ax.set_xlim(limx[0]-2, limx[1]+2)
        ax2.set_xlim(limx2[0]-2, limx2[1]+2)
        ax.yaxis.set_major_formatter(FormatStrFormatter('%.0f'))
        ax2.yaxis.set_major_formatter(FormatStrFormatter('%.0f'))
        ax.legend(loc = 2)
        ax2.legend()
       

        meta = {'Script':'/Users/amartinez/Desktop/Projects/SOMA_HST_pm/scripts/hst_relative_alignment.py'}
        plt.savefig(f'/Users/amartinez/Desktop/PhD/My_papers/SOMA/images/GaiaDR{dataR}_resi_{zone}_{red_techn}.png',bbox_inches = 'tight', dpi = 300, transparent = True, metadata = meta)

        
        # %%
        
        region_vectors(
            table=cat1_mi,
            ra_col='ra',
            dec_col='dec',
            pmra_col='pm_x',
            pmdec_col='pm_y',
            name=f'{zone}_{band}_f{band}_vec_all',
            save_in = tmp1,
            color='blue',
            wcs='fk5',
            scale=1
        )
        
        region_vectors(
            table=gaia_m,
            ra_col='ra',
            dec_col='dec',
            pmra_col='pm_x',
            pmdec_col='pm_y',
            name=f'gaia_{zone}_f{band}_vec',
            save_in = tmp1,
            color='red',
            wcs='fk5',
            scale=1,
            width = 5
        )
        # %%
        
    if look_for_cluster == 'yes':
        
       
        
        modes = ['pm_xy_color']
        # modes = ['pm_xy']
        knn = 20
        gen_sim = 'kernnel'
        sim_lim ='minimun'
        # sim_lim ='mean'
    
        clus_dic = cluster_finder.finder(cat1_mi, 'pm_x', 'pm_y',
                                     'xp', 'yp', 
                                     'ra', 'dec',
                                     modes[0],
                                     f'{matching_band}','H',
                                     knn,gen_sim,sim_lim, save_reg = tmp1)
    
# %%
        
    # for k in clus_dic:
    #     print(k)
        # clus_dic[f'{k}'].write(tmp1 + f'{k}_H{matching_band}.txt', format = 'ascii', overwrite = True)
    # clus_dic['clus_0'].write(tmp1 + f'clus0_H{matching_band}.txt', format = 'ascii', overwrite = True)
         
   
        
        























