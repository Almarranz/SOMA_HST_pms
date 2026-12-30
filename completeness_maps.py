#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
from astropy.io import fits
from scipy.ndimage import convolve


# In[2]:


def create_circular_mask(radius):
    diameter = 2 * radius + 1
    center = radius
    y, x = np.ogrid[-center:center+1, -center:center+1]
    mask = x**2 + y**2 <= radius**2
    return mask.astype(float)


# In[3]:


def sum_in_circle(arr, radius):
    mask = create_circular_mask(radius)
    return convolve(arr, mask, mode='constant', cval=0.0)


# In[4]:


chip = 'nrca1'
pointing = 6
pixscale = 0.05
radius = 50

# path = f'F212N/{chip}_p{pointing}/Completeness/'
# band = '160W'
band = '110W'
zone = 'AFGL5180'
epoch = 1
path = f'/Users/amartinez/Desktop/Projects/SOMA_HST_pm/sf/results/{zone}/F{band}/epoch{epoch}/completeness/'

mag_min = 13   #minimum magnitude for which completeness is tested
mag_max = 24   #maximum magnitude for which completeness is tested
mag_step = 1 #magnitude step for which completeness is tested
mags = np.arange(mag_min,mag_max+mag_step,mag_step)
print(mags)


# In[5]:


#radius = 100
#inmap = fits.getdata(path + f'inmap{16:.4f}.fits')
#inmap = inmap[0:1000,0:1000]
#outmap = fits.getdata(path + f'outmap{16:.4f}.fits')
#outmap = outmap[0:1000,0:1000]
#in_summed = sum_in_circle(inmap, radius)
#out_summed = sum_in_circle(outmap, radius)
#in_summed = in_summed.astype('float64')
#out_summed = out_summed.astype('float64')
#comp_map = np.divide(out_summed, in_summed, out=np.zeros_like(in_summed), where=out_summed!=0)
#fits.writeto(f'{path}hhh.fits',comp_map,overwrite=True)


# In[6]:


for thismag in mags:
    inmap = fits.getdata(path + f'inmap{thismag:.0f}.fits')
    outmap = fits.getdata(path + f'outmap{thismag:.0f}.fits')
    print(f'Read in maps for magnitude {thismag:.0f}.')
    in_summed = sum_in_circle(inmap, radius)
    out_summed = sum_in_circle(outmap, radius)
    in_summed = in_summed.astype('float64')
    out_summed = out_summed.astype('float64')
    comp_map = np.divide(out_summed, in_summed, out=np.zeros_like(in_summed), where=out_summed!=0)
    fits.writeto(f'{path}completeness{thismag:.0f}.fits',comp_map,overwrite=True)
    print(f'Processed magnitude {thismag:.0f}.')



# In[7]: completeness with Poisson errors
completeness_mean, completeness_err = [], []


error_mode = 'wilson'      # 'poisson' | 'binomial' | 'wilson'

def wilson(k, n, z=1.0):
    p = k / n
    denom = 1 + z**2 / n
    center = (p + z**2 / (2*n)) / denom
    half = z * np.sqrt(p*(1-p)/n + z**2/(4*n**2)) / denom
    return center - half, center + half

completeness_mean, err_lo, err_hi = [], [], []

for thismag in mags:
    inmap  = fits.getdata(path + f'inmap{thismag:.0f}.fits')
    outmap = fits.getdata(path + f'outmap{thismag:.0f}.fits')

    n_in  = np.sum(inmap,  dtype='float64')
    n_out = np.sum(outmap, dtype='float64')
    comp  = n_out / n_in if n_in > 0 else 0.0

    if n_in <= 0:
        lo = hi = 0.0
    elif error_mode == 'poisson':          # sqrt(N_detected) / N_injected
        lo = hi = np.sqrt(n_out) / n_in
    elif error_mode == 'binomial':
        lo = hi = np.sqrt(comp * (1 - comp) / n_in)
    elif error_mode == 'wilson':
        w_lo, w_hi = wilson(n_out, n_in)
        lo, hi = comp - w_lo, w_hi - comp
    else:
        raise ValueError(f'Unknown error_mode: {error_mode}')

    completeness_mean.append(comp)
    err_lo.append(lo)
    err_hi.append(hi)
    print(f'Mag {thismag:.0f}: N_in={n_in:.0f}, N_out={n_out:.0f}, '
          f'completeness = {comp*100:.1f} % (-{lo*100:.1f}/+{hi*100:.1f}) [{error_mode}]')

completeness_mean = np.array(completeness_mean)
err_lo, err_hi = np.array(err_lo), np.array(err_hi)
# completeness_mean = []

# for thismag in mags:  
#     inmap = fits.getdata(path + f'inmap{thismag:.0f}.fits')
#     outmap = fits.getdata(path + f'outmap{thismag:.0f}.fits')
#     print(f'Read in maps for magnitude {thismag:.0f}.')

#     in_summed = sum_in_circle(inmap, radius).astype('float64')
#     out_summed = sum_in_circle(outmap, radius).astype('float64')
#     # --- completeness promedio global ---
#     total_in = np.sum(in_summed)
#     total_out = np.sum(out_summed)

#     comp_global = total_out / total_in if total_in > 0 else 0
#     completeness_mean.append(comp_global)

#     print(f'Processed magnitude {thismag:.0f}. Completeness = {comp_global:.3f}')




# %%

import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits

fig, ax = plt.subplots(1, 1, figsize = (4,3))
# fig, ax = plt.subplots(1, 1)
# ax.set_title(f'{zone}')
# ax.errorbar(mags, completeness_mean*100,
#             yerr=[err_lo*100, err_hi*100],      # symmetric modes just have lo == hi
#             marker='.', capsize=3, lw=1.5)
ax.plot(mags, np.array(completeness_mean)*100, label = f'{zone}')
ax.set_xlabel(f'[F{band}]')
ax.set_ylabel('Completeness [%]')
ax.set_ylim(1, 110)
ax.set_yticks(np.arange(20, 110, 20))
ax.set_xticks(np.arange(mag_min-1, mag_max+1, 1))
ax.legend()
ax.axhline(80, color ='r', ls = 'dashed', lw = 1)
meta = {'Script':'/Users/amartinez/Desktop/Projects/SOMA_HST_pm/scripts/completeness_maps.py'}
plt.savefig(f'/Users/amartinez/Desktop/PhD/My_papers/SOMA/images/completenes_zone{zone}_band{band}_ep{epoch}.png',bbox_inches = 'tight', dpi = 300, transparent = True, metadata = meta)

ax.grid(ls='-.')

outfile = f'{path}completeness_{zone}_F{band}_epoch{epoch}.txt'
np.savetxt(outfile,
           np.column_stack([mags, completeness_mean*100, err_lo*100, err_hi*100]),
           fmt=['%.1f', '%.3f', '%.3f', '%.3f'],
           header='mag completeness_pct err_lo_pct err_hi_pct')
print(f'Saved {outfile}')

# ... savefig as before

# fig, ax = plt.subplots(1,1)
# ax.set_title(f'{zone}')
# ax.plot(mags, np.array(completeness_mean)*100, marker='o')
# ax.set_xlabel(f'F{band}')
# ax.set_ylabel('Completeness [%]')
# # ax.set_ylim(0.4, 1.05)
# ax.set_ylim(4, 110)
# ax.set_yticks(np.arange(0, 110, 10))
# ax.set_xticks(np.arange(11, 23, 1))
# ax.grid(ls ='-.')

# #plt.gca().invert_xaxis()  # importante en astronomía
# #plt.grid()
# # plt.show()
# meta = {'Script':'/Users/amartinez/Desktop/Projects/SOMA_HST_pm/scripts/completeness_maps.py'}
# plt.savefig(f'/Users/amartinez/Desktop/PhD/My_papers/SOMA/images/completenes_zone{zone}_band{band}_ep{epoch}.png',bbox_inches = 'tight', dpi = 300, transparent = True, metadata = meta)


# In[ ]:




