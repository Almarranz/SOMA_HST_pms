#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compare the RELATIVE proper motions (hst_relative_alignment.py) with the
ABSOLUTE proper motions (hst_gaia_alignment.py) of the same field.

Both catalogues give pm_x (east) and pm_y (north) in mas/yr on a tangent plane,
so the difference abs - rel should be:
  - a constant offset  -> the mean motion of the reference stars used to define
                          the relative frame (i.e. the zero point the relative
                          PMs are missing),
  - plus noise          -> it should be ~sqrt(dpm_abs**2 + dpm_rel**2) if the
                          quoted uncertainties are realistic,
  - and nothing else    -> no trend with position (alignment residuals) or with
                          magnitude.
"""
import numpy as np
import matplotlib.pyplot as plt
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.stats import sigma_clipped_stats, sigma_clip

# %% Parameters
zone = 'G028.20-00.05'
band = '160w'
epoch_ref = 1                      # both catalogues hold epoch-1 positions
max_sep = 0.05*u.arcsec            # sky matching radius
sig_clip = 3                       # sigma for the clipped statistics
poly_deg = 4                       # degree of the 2D surface fitted to abs - rel vs (x, y)
outlier_thr = 1.0                  # mas/yr away from that surface -> individual outlier

base = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/'
pruebas = base + 'pruebas/'
rel_file = base + f'sf/results/{zone}/F{band.upper()}/pm_{zone}_{band}_posEpo{epoch_ref}_ori.txt'
abs_file = pruebas + f'hst_gaia_{zone}_cat{epoch_ref}.ecvs'

# %% Load and match
rel = Table.read(rel_file, format='ascii')
ab = Table.read(abs_file, format='ascii.ecsv')

c_rel = SkyCoord(rel['ra'], rel['dec'], unit='deg')
c_abs = SkyCoord(ab['ra'], ab['dec'], unit='deg')
idx, d2d, _ = c_abs.match_to_catalog_sky(c_rel)
good = d2d < max_sep

# keep only one-to-one matches
i_abs = np.where(good)[0]
i_rel = idx[good]
_, first, counts = np.unique(i_rel, return_index=True, return_counts=True)
unique = np.isin(i_rel, i_rel[first[counts == 1]])
A = ab[i_abs[unique]]
R = rel[i_rel[unique]]
print(f'Relative: {len(rel)}  Absolute: {len(ab)}  Matched (1-to-1, <{max_sep}): {len(A)}')
print(f'Median H(abs) - H(rel) of matched stars: {np.median(A["H"] - R["H"]):.3f} mag')

# Same centroids in both catalogues? Then measurement errors cancel in abs - rel
# and the only thing left is the difference between the two alignments.
shared = np.mean(np.isclose(A['f'], R['f'])) > 0.9
print('Both catalogues share the same centroids/fluxes: measurement errors cancel '
      'in abs - rel' if shared else
      'Catalogues come from different extractions: abs - rel includes centroid noise')


def poly_design(x, y, deg):
    return np.vstack([x**i*y**j for i in range(deg + 1)
                      for j in range(deg + 1 - i)]).T


# %% Differences
res = {}
for ax in ('x', 'y'):
    D = np.asarray(A[f'pm_{ax}'] - R[f'pm_{ax}'])
    e = np.sqrt(np.asarray(A[f'dpm_{ax}'])**2 + np.asarray(R[f'dpm_{ax}'])**2)
    mean, med, std = sigma_clipped_stats(D, sigma=sig_clip)
    clip = ~sigma_clip(D, sigma=sig_clip).mask
    # linear trend with position (arcsec, Gaia tangent plane)
    X = np.vstack([np.ones(len(A)), A['x'], A['y']]).T
    coef, *_ = np.linalg.lstsq(X[clip], D[clip], rcond=None)
    # smooth 2D surface: the position-dependent part of abs - rel
    Xp_ = poly_design(np.asarray(A['x']), np.asarray(A['y']), poly_deg)
    keep = np.ones(len(D), bool)
    for _ in range(5):
        c_s, *_ = np.linalg.lstsq(Xp_[keep], D[keep], rcond=None)
        surf = Xp_ @ c_s
        keep = np.abs(D - surf) < outlier_thr
    r_surf = D - surf
    out = ~keep
    res[ax] = dict(D=D, e=e, med=med, std=std, clip=clip, coef=coef,
                   surf=surf, r_surf=r_surf, out=out)
    print(f'\npm_{ax}:  abs - rel  median = {med:.3f}  mean = {mean:.3f}  '
          f'clipped std = {std:.3f} mas/yr  (raw std {np.std(D):.3f})')
    print(f'   expected std from quoted errors (median) = {np.median(e):.3f} mas/yr'
          + ('  [not applicable: shared centroids]' if shared else ''))
    print(f'   gradient: d/dx = {coef[1]*1e2:.2f}, d/dy = {coef[2]*1e2:.2f} '
          f'(mas/yr per 100 arcsec)')
    p1, p99 = np.percentile(surf[keep] - med, [1, 99])
    print(f'   deg-{poly_deg} surface vs (x, y): spans {p1:+.2f} to {p99:+.2f} mas/yr '
          f'around the offset (1-99%); std of surface {np.std(surf[keep]):.3f}')
    print(f'   star-by-star rms after removing the surface: {np.std(r_surf[keep]):.3f} mas/yr')
    print(f'   {out.sum()} stars more than {outlier_thr} mas/yr off the surface:')
    for k in np.where(out)[0]:
        print(f'      H = {R["H"][k]:.2f}  x = {A["x"][k]:6.1f}"  y = {A["y"][k]:6.1f}"  '
              f'abs = {A[f"pm_{ax}"][k]:6.2f}  rel = {R[f"pm_{ax}"][k]:6.2f}  '
              f'(off by {r_surf[k]:+.2f})')
    for lo, hi in [(14, 16), (16, 18), (18, 20), (20, 24)]:
        s = (R['H'] >= lo) & (R['H'] < hi)
        if s.sum() > 5:
            _, m_, s_ = sigma_clipped_stats(D[s], sigma=sig_clip)
            print(f'   H {lo}-{hi}: n = {s.sum():4d}  median {m_:6.3f}  std {s_:.3f}  '
                  f'after surface {np.std(r_surf[s & keep]):.3f}  '
                  f'expected {np.median(e[s]):.3f}')

# Epoch-1 positions: how well do the two catalogues agree star by star?
# (linear transformation rel (xp, yp) -> abs (x, y), bright stars)
bright = R['H'] < 16
Xp = np.vstack([np.ones(len(R)), R['xp'], R['yp']]).T
print('\nEpoch-1 position agreement after a linear fit (H < 16):')
for ax in ('x', 'y'):
    t = np.asarray(A[ax])
    keep = bright.copy()
    for _ in range(3):
        co, *_ = np.linalg.lstsq(Xp[keep], t[keep], rcond=None)
        r = (t - Xp @ co)*1e3
        keep = bright & ~sigma_clip(r, sigma=sig_clip).mask
    print(f'   {ax}: rms = {np.std(r[keep]):.2f} mas')

# %% Figure
col = {'x': '#257de0', 'y': '#f47230'}
lab = {'x': r'$\mu_{x}$', 'y': r'$\mu_{y}$'}
fig, axs = plt.subplots(3, 2, figsize=(11, 13))

for j, ax in enumerate(('x', 'y')):
    r_ = res[ax]
    D, e, med, std, clip = r_['D'], r_['e'], r_['med'], r_['std'], r_['clip']
    r_surf, out = r_['r_surf'], r_['out']

    # 1) absolute vs relative
    a = axs[0, j]
    a.scatter(R[f'pm_{ax}'], A[f'pm_{ax}'], s=3, alpha=0.4, color=col[ax])
    lim = np.percentile(np.r_[R[f'pm_{ax}'], A[f'pm_{ax}'] - med], [0.5, 99.5])
    xx = np.linspace(*lim, 10)
    a.plot(xx, xx + med, color='k', lw=1, label=f'1:1 + offset ({med:.2f} mas/yr)')
    a.set_xlim(lim)
    a.set_ylim(lim + med)
    a.set_xlabel(f'{lab[ax]} relative [mas/yr]')
    a.set_ylabel(f'{lab[ax]} absolute [mas/yr]')
    a.legend(loc='upper left', frameon=False)

    # 2) difference vs magnitude, observed scatter vs expected from errors
    a = axs[1, j]
    a.scatter(R['H'], D - med, s=3, alpha=0.4, color=col[ax])
    bins = np.arange(np.floor(R['H'].min()), np.ceil(R['H'].max()) + 0.5, 0.5)
    cen, obs, obs_s, exp_ = [], [], [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = (R['H'] >= lo) & (R['H'] < hi)
        if s.sum() >= 15:
            cen.append(0.5*(lo + hi))
            obs.append(sigma_clipped_stats(D[s], sigma=sig_clip)[2])
            obs_s.append(np.std(r_surf[s & ~out]))
            exp_.append(np.median(e[s]))
    cen, obs, obs_s, exp_ = map(np.asarray, (cen, obs, obs_s, exp_))
    a.plot(cen, obs, color='k', lw=2, label='observed $\\pm\\sigma$')
    a.plot(cen, -obs, color='k', lw=2)
    a.plot(cen, obs_s, color='k', lw=1.5, ls=':',
           label=f'$\\pm\\sigma$ after removing deg-{poly_deg} (x, y) surface')
    a.plot(cen, -obs_s, color='k', lw=1.5, ls=':')
    a.plot(cen, exp_, color='k', lw=1.5, ls='--',
           label='expected from errors' + (' (if independent)' if shared else ''))
    a.plot(cen, -exp_, color='k', lw=1.5, ls='--')
    a.axhline(0, color='0.6', lw=0.8)
    a.set_ylim(-4*std, 4*std)
    a.set_xlabel('H [mag] (relative catalogue)')
    a.set_ylabel(f'$\\Delta${lab[ax]} (abs - rel {-med:+.2f}) [mas/yr]')
    a.legend(loc='upper left', frameon=False)

    # 3) difference on the sky (diverging, centred on the offset)
    a = axs[2, j]
    sc = a.scatter(A['x'][~out], A['y'][~out], c=(D - med)[~out], s=6,
                   cmap='RdBu_r', vmin=-2*std, vmax=2*std)
    if out.any():
        a.scatter(A['x'][out], A['y'][out], marker='x', s=40, color='k',
                  lw=1.2, label=f'> {outlier_thr} mas/yr off surface')
        a.legend(loc='lower left', frameon=False, fontsize=8)
    a.invert_xaxis()   # east to the left
    a.set_aspect('equal')
    a.set_xlabel('x [arcsec] (east)')
    a.set_ylabel('y [arcsec] (north)')
    a.set_title(f'grad: {r_["coef"][1]*1e2:.2f}, {r_["coef"][2]*1e2:.2f} '
                'mas/yr per 100"', fontsize=10)
    fig.colorbar(sc, ax=a, label=f'$\\Delta${lab[ax]} - offset [mas/yr]')

fig.suptitle(f'{zone} F{band.upper()}: absolute vs relative PMs  '
             f'(N = {len(A)})', fontsize=13)
fig.tight_layout()
out_png = pruebas + f'compare_rel_abs_pm_{zone}_{band}.png'
fig.savefig(out_png, dpi=150, bbox_inches='tight')
print(f'\nFigure saved: {out_png}')

# %% Histograms of the residuals: mu_x, mu_y and H
# Statistics are sigma-clipped (sig_clip); sigma_mean = sigma / sqrt(N_used)
hist_items = [
    ('x', res['x']['D'], f'$\\Delta${lab["x"]} = abs - rel [mas/yr]', 'mas/yr', col['x']),
    ('y', res['y']['D'], f'$\\Delta${lab["y"]} = abs - rel [mas/yr]', 'mas/yr', col['y']),
    ('H', np.asarray(A['H'] - R['H']), '$\\Delta$H = H(abs) - H(rel) [mag]', 'mag', '#00b894'),
]
fig_h, axs_h = plt.subplots(1, 3, figsize=(16, 4.8))
print('\nResidual histograms (sigma-clipped at %.0f sigma):' % sig_clip)
for a, (name, vals, xlabel, unit, c) in zip(axs_h, hist_items):
    vals = vals[np.isfinite(vals)]
    kept = vals[~sigma_clip(vals, sigma=sig_clip).mask]
    n = len(kept)
    mean, sig = np.mean(kept), np.std(kept, ddof=1) if n > 1 else 0.0
    sig_mean = sig/np.sqrt(n)
    print(f'   {name}: mean = {mean:.4f} +/- {sig_mean:.4f} {unit} (sigma of the mean),  '
          f'sigma = {sig:.4f},  N = {n} ({len(vals) - n} clipped)')

    # histogram range: mean +/- 5 sigma (or a small window if there is no spread)
    half = 5*sig if sig > 0 else 0.05
    lo, hi = mean - half, mean + half
    n_out = np.sum((vals < lo) | (vals > hi))
    # odd number of bins so the central bin is centred on the mean
    h_n, _, _ = a.hist(vals, bins=61, range=(lo, hi), histtype='stepfilled', color=c, alpha=0.35)
    a.hist(vals, bins=61, range=(lo, hi), histtype='step', color=c, lw=1.5)
    a.set_ylim(0, 1.45*h_n.max())   # headroom for the legend
    nd = 4 if unit == 'mag' else 3
    a.axvline(mean, color='k', lw=2,
              label=f'mean = {mean:.{nd}f} $\\pm$ {sig_mean:.{nd}f} {unit}\n($\\pm$ = $\\sigma$ of the mean)')
    a.axvspan(mean - sig_mean, mean + sig_mean, color='k', alpha=0.25, lw=0)
    a.axvline(mean - sig, color='k', lw=1.2, ls='--', label=f'$\\pm\\sigma$ = {sig:.{nd}f} {unit}')
    a.axvline(mean + sig, color='k', lw=1.2, ls='--')
    a.set_xlim(lo, hi)
    a.set_xlabel(xlabel)
    a.set_ylabel('N stars')
    a.set_title(f'N = {n} used, {len(vals) - n} clipped'
                + (f', {n_out} outside plot' if n_out else ''), fontsize=10)
    a.legend(loc='upper left', frameon=False, fontsize=9)

fig_h.suptitle(f'{zone} F{band.upper()}: absolute - relative residuals', fontsize=13)
fig_h.tight_layout()
out_png_h = pruebas + f'compare_rel_abs_pm_{zone}_{band}_hist.png'
fig_h.savefig(out_png_h, dpi=150, bbox_inches='tight')
print(f'Figure saved: {out_png_h}')
