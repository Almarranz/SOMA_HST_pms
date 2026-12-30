# HST astrophotometry pipeline

The scripts are located in `/Users/amartinez/Desktop/Projects/SOMA_HST_pm/scripts/`

We have data in four different filters: F110W (J band), F128N (PaB), F160W (H band), and F164N (FeII). Two different epochs, with a ~7 to 10 years basetime, in 7 different regions  
## Photometry

First, we run *Starfinder* over the "drizzeled" images. (Drizzeled images have been corrected from distortions, cosmic rays etc)
> The version with the `_noAlig.pro` subfix are for the HST drizzeld imagaes that *ARE NOT ALIGN WITH GAIA*. The works in the same way but they produces star lists with different names.

> **Start IDL in this folder (changed Dec 2026).** `starfinder.pro` here is a copy of the installed *Starfinder* with one fix, and IDL only uses it when it is started in this folder. The installed version can swap the fluxes of two close stars, which gave some bright stars a false change of more than 1 mag between epochs. To check which one is used:
>
>     idl -e "resolve_routine, 'starfinder' & print, routine_filepath('starfinder')"

1. `extractpsf_GUI_noAlig.pro` 
    Extract the psf.

 
        idl -e "extractpsf_GUI_noAlig, '<zone>', '<band>', '<epoch>'"

    > That is an apadted version of *Starfinder* widget, that uses ``PSF_EXTRACT``, that gives higher SNR PSFs than ``PSFMAKER``somehow.  If you want to use the widget type ``idl 87`` and then ``> xtstarfinder``. Find the *Starfinder widget manual* in `/Users/amartinez/Desktop/PhD/StarFinder/starfinder_manual.pdf`

2. `astrophot_noAlig.pro`
   
    Generate the stars lists.

         idl -e "astrophot_noAlig, '<zone>', '<band>', '<epoch>'"

    Run it for F160W **and** for the band you match it with in step 3 (F110W by default). The list is written to `sf/results/<zone>/f<band>/epoch<epoch>/hst_<zone>_epoch<epoch>_stars_f<band>.txt`.

    > **Noise map (changed Dec 2026, commit `7bfc103`).** The noise map is the Poisson noise `sqrt(im*EXPTIME)/EXPTIME`, in e/s. Pixels with no data (NaN outside the footprint, set to 0) used to get noise = 0, and StarFinder then gives them a weight ~1e15 times larger than any real pixel, which spoils the fit of stars whose fit box touches them. They now get noise = 1e10, i.e. no weight. Star lists made before this change should be regenerated.

### Alternative: Rainer's original scripts (`_ori` lists)

These make the PSF with ``PSFMAKER`` instead of ``PSF_EXTRACT``. Use them instead of steps 1 and 2, or as well as them: the products go to the same folders, with names ending in `_ori`.

    idl -e "extractpsf_orig"
    idl -e "astrophot_orig"

- They take no arguments. Set `zones`, `filters` and `epochs` at the top of **both** scripts, and run `extractpsf_orig` first.
- As in step 2, run them for F160W **and** for the band you match it with in step 3.
- PSF: `sf/results/<zone>/f<band>/epoch<epoch>/tmp/psf_<band>ep<epoch>_ori.fits`
- Star list: `sf/results/<zone>/f<band>/epoch<epoch>/hst_<zone>_epoch<epoch>_stars_f<band>_ori.txt`

> **PSF and noise map (changed Dec 2026).** The PSF used to keep a constant background, which made the `_ori` magnitudes about 1 mag too bright (measured in F160W for G028.20-00.05). This is fixed in `psfmaker.pro` and `extractpsf_orig.pro`, and pixels with no data are now treated as in step 2. `_ori` lists made before this change should be regenerated. The old PSFs in the data folders are no longer used.




### Choosing `min_correlation` for each field

We use one `min_correlation` value per field: **0.9** for fields with low diffuse emission and **0.95** for fields with high diffuse emission. Within a field, use the same value for both epochs and for H and J. Otherwise, matches are lost artificially.

Current values (Dec 2026):

| Field | Diffuse emission | `min_correlation` |
|---|---|---|
| AFGL5180 | Yes | 0.95 |
| G028.20-00.05 | No | 0.90 |
| G032.03+00.05 | No | 0.90 |
| G35.2-0.74N | Yes | 0.95 |
| G339.88-01.26 | Yes | 0.95 |
| IRAS07299-1651 | Yes | 0.95 |
| IRAS16562-3959 | Yes | 0.95 |

`astrophot_noAlig.pro`, `astrophot_orig.pro` and `completeness_hst_orig.pro` set the value from the name of the field. The 0.90 fields are listed in the `min_correlation` line of each script, and any other field gets 0.95. If a field changes group, change that line in the three scripts. `completeness_hst.pro` has no value of its own: it reads the one used by `astrophot_noAlig.pro` (see the completeness section).

To check the group of a field with a number:

1. Run `astrophot_noAlig.pro` with `min_correlation = 0.9` (set by hand for this test) in F160W, for both epochs. It saves the StarFinder background as `..._bg160w.fits` in each `tmp` folder.
2. In each background map, ignore pixels outside the footprint. In a clean part of the image, measure the typical sky level and its scatter: `med = median(bg)` and `sig = 1.4826 × median(|bg − med|)`.
3. Measure the fraction of pixels in the footprint with `bg > med + 5 × sig`.
4. If that fraction is above the cut in either epoch, the field is "high emission". **The cut is still to be chosen**, once all the fields have been measured. Use the same cut for all of them.
5. Run the final photometry with the value of the field, for both epochs and for H and J.

Things to keep in mind:

- In the high-emission fields, 0.95 can also remove real stars from the clean parts of the image. Compare the 0.95 list with the 0.9 one, and check that bright stars are not lost. The `c` column of the lists gives the correlation of each star.
- Run the completeness test for each field with the `min_correlation` of that field, and with the same StarFinder settings as the photometry. Use `completeness_hst.pro` for the lists of `astrophot_noAlig.pro`, and `completeness_hst_orig.pro` for the `_ori` lists of `astrophot_orig.pro`.
- Star counts from 0.9 and 0.95 fields are not directly comparable without the completeness correction.
- Give the rule, the cut and the value used for each field in the paper.



## Astrometry

We align the stars list witn the *Gaia* stars. By default we a use a degree 2 polynomial.

The Python scripts run in the `spyder-env` environment, from Spyder or with `~/miniforge3/envs/spyder-env/bin/python <script>.py`. The zone, bands and options below are set at the top of each script.

3. `hst_filter_matching.py`. Make a match between H and J bands. 
It store a table with both magnuted calibrated, and xp and yp coordiates proyected to the same tg plane.

    - Input: the `hst_<zone>_epoch<epoch>_stars_f<band>.txt` lists from step 2.
    - Output: `hst_<zone>_epoch<epoch>_HJ.txt` in `sf/results/<zone>/f160w/epoch<epoch>/`, plus the calibrated single-band lists `calib_<zone>_EP<epoch>_f<band>.txt`.
    - `red_techn` chooses the star lists (it replaces `red_ori`). Use the same value here and in step 5:
        - `'other'`: the lists from step 2.
        - `'Original'`: the `_ori` lists from Rainer's original scripts. The output names also end in `_ori`.
    - **H–J match (changed Dec 2026).** The match is one-to-one: an H and a J star are paired only if each is the other's nearest neighbour within `max_sep` = 80 mas. Before, one J star could be assigned to two H stars.

4. `hst_gaia_alignment.py`

   >  `hst_photometry.py` I intruced the ZP calculation and calibration inside the alignment script.
   > For the ZP calculation a function is called ``from hst_irZP import get_vegazp``. This escripts is in */Users/amartinez/Desktop/pythons_imports/hst_irZP.py*

5. `hst_relative_alignment.py`. This calculate the relative proper motions (using one of the epochs as reference frame). Also calculates the ZP with ``from hst_irZP import get_vegazp``

    - `red_techn` chooses the star lists, as in step 3, and `matching_lists` chooses between the single-band and the matched ones:

        | | `red_techn = 'other'` | `red_techn = 'Original'` |
        |---|---|---|
        | `matching_lists = 0` (single band) | `hst_<zone>_epoch<epoch>_stars_f<band>.txt` | `hst_<zone>_epoch<epoch>_stars_f<band>_ori.txt` |
        | `matching_lists = 1` (from step 3) | `hst_<zone>_epoch<epoch>_HJ.txt` | `hst_<zone>_epoch<epoch>_HJ_ori.txt` |

    - `matching_band` sets the second band (`'J'` by default, or `'Paβ'`). The script prints the name of each list it reads.
    - Output: `pm_<zone>_<band>_posEpo1.txt` in `sf/results/<zone>/f<band>/`, ending in `_ori.txt` with `'Original'`.
    - **Epoch matching (changed Dec 2026).** Before the alignment, the two epochs are matched like this:
        1. The full lists are used, before the `J < 99` cut, so a star without a J counterpart cannot drop out and let a faint neighbour take its place.
        2. The median offset between the two epochs' coordinates is measured and removed (about +4 mas in RA and −48 mas in Dec for G028.20-00.05).
        3. Only pairs that are each other's nearest neighbour within `max_sep` = 50 mas are kept.
        4. The `J < 99` and position-error cuts are then applied to the pairs.

      The script prints the offset and the number of pairs. Before this change, some bright stars were paired with a faint neighbour. Together with the flux swaps in *Starfinder* (see Photometry), this gave huge magnitude differences between the epochs. Stars that still change by more than 1 mag in H and also change in J are probably real variables.

## Re-running lists made before the Dec 2026 fixes

Restart IDL in this folder first. All star lists made before the `starfinder.pro` fix need this, including the ones already made with the new noise map.

1. `astrophot_noAlig.pro` for F160W and F110W, both epochs. The PSFs from `extractpsf_GUI_noAlig.pro` can be kept.
2. `hst_filter_matching.py` with `red_techn = 'other'` (overwrites the `_HJ.txt` and `calib_` files).
3. `hst_relative_alignment.py` with `matching_lists = 1` and `red_techn = 'other'`.

For the `_ori` lists, run `extractpsf_orig.pro` and then `astrophot_orig.pro` in step 1 (these PSFs must be made again), and set `red_techn = 'Original'` in steps 2 and 3.


## Completenss

We run completeness test bases on Lucia´s scripts for JWST

1. `completeness_hst.pro`
Inyect and restore simulated stars of differente maginitude. 

    The magnitude (`thismag`), the zone and the filter are the arguments of the script, so each run does one magnitude of one zone and filter. The epoch is fixed in the script (`epoch = '1'`). To run magnitudes 13 to 24 for a list of zones and filters, five at a time:

    ```bash
    IDLBIN=/Applications/exelis/idl84/bin/idl
    parallel -j 5 --bar "IDL_CPU_TPOOL_NTHREADS=1 $IDLBIN -e \"completeness_hst, {3}, '{1}', '{2}'\"" ::: AFGL5180 G028.20-00.05 G032.03+00.05 G35.2-0.74N G339.88-01.26 IRAS07299-1651 IRAS16562-3959 ::: 160w 110w ::: {13..24}
    ```

    The lists after each `:::` are the zones, the filters and the magnitudes. All the magnitudes of one zone and filter are started before the next filter, and then the next zone. Add `--dry-run` after `parallel` to print the commands without running them.

    `sf_thresh` and `min_correlation` are not set in `completeness_hst.pro`. It reads them from `sf_params_<zone>_<filter>_<epoch>.txt` in `tmp/`, which `astrophot_noAlig.pro` writes with each star list. Run `astrophot_noAlig.pro` first for that zone, filter and epoch.

    There are two versions. Use the one that matches the star lists:

    | Script | Valid for | PSF (in `tmp/`) | `back_box` | `deblend` | Output folder |
    |---|---|---|---|---|---|
    | `completeness_hst.pro` | `astrophot_noAlig.pro` lists | `psf_gui_<band>ep<epoch>.fits` | 20 | 0 | `completeness/` |
    | `completeness_hst_orig.pro` | `astrophot_orig.pro` lists (`_ori`) | `psf_<band>ep<epoch>_ori.fits` | 10 | 1 | `completeness_ori/` |

    In `completeness_hst_orig.pro`, set `zone`, `filter`, `epoch` and `thismag` at the top of the script. Both need the zero point file `ZP_<zone>_<band>_<epoch>.txt` in `tmp/`, which `hst_filter_matching.py` writes. The output files have the same names in both folders. To make the maps of the `_ori` version, change `completeness/` to `completeness_ori/` in `path`, in `completeness_maps.py`.
 
2. `completenss_map.pro`
Generates the plots based on the detected stars from previous scripts.