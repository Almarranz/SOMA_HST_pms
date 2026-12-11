# HST astrophotometry pipeline

The scripts are located in `/Users/amartinez/Desktop/Projects/SOMA_HST_pm/scripts/`

We have data in four different filters: F110W (J band), F128N (PaB), F160W (H band), and F164N (FeII). Two different epochs, with a ~7 to 10 years basetime, in 7 different regions  
## Photometry

First, we run *Starfinder* over the "drizzeled" images. (Drizzeled images have been corrected from distortions, cosmic rays etc)
> The version with the `_noAlig.pro` subfix are for the HST drizzeld imagaes that *ARE NOT ALIGN WITH GAIA*. The works in the same way but they produces star lists with different names.

1. `extractpsf_GUI_noAlig.pro` 
    Extract the psf.

 
        idl -e "extractpsf_GUI_noAlig, '<zone>', '<band>', '<epoch>'"

    > That is an apadted version of *Starfinder* widget, that uses ``PSF_EXTRACT``, that gives higher SNR PSFs than ``PSFMAKER``somehow.  If you want to use the widget type ``idl 87`` and then ``> xtstarfinder``. Find the *Starfinder widget manual* in `/Users/amartinez/Desktop/PhD/StarFinder/starfinder_manual.pdf`

2. `astrophot_noAlig.pro`
   
    Generate the stars lists.

         idl -e "astrophot_noAlig, '<zone>', '<band>', '<epoch>'"

    Run it for F160W **and** for the band you match it with in step 3 (F110W by default). The list is written to `sf/results/<zone>/f<band>/epoch<epoch>/hst_<zone>_epoch<epoch>_stars_f<band>.txt`.

    > **Noise map (changed Dec 2026, commit `7bfc103`).** The noise map is the Poisson noise `sqrt(im*EXPTIME)/EXPTIME`, in e/s. Pixels with no data (NaN outside the footprint, set to 0) used to get noise = 0, and StarFinder then gives them a weight ~1e15 times larger than any real pixel, which spoils the fit of stars whose fit box touches them. They now get noise = 1e10, i.e. no weight. Star lists made before this change should be regenerated.


## Astrometry

We align the stars list witn the *Gaia* stars. By default we a use a degree 2 polynomial.

The Python scripts run in the `spyder-env` environment, from Spyder or with `~/miniforge3/envs/spyder-env/bin/python <script>.py`. The zone, bands and options below are set at the top of each script.

3. `hst_filter_matching.py`. Make a match between H and J bands. 
It store a table with both magnuted calibrated, and xp and yp coordiates proyected to the same tg plane.

    - Input: the `hst_<zone>_epoch<epoch>_stars_f<band>.txt` lists from step 2.
    - Output: `hst_<zone>_epoch<epoch>_HJ.txt` in `sf/results/<zone>/f160w/epoch<epoch>/`, plus the calibrated single-band lists `calib_<zone>_EP<epoch>_f<band>.txt`.
    - `red_ori = 0` uses the lists from step 2. `red_ori = 1` uses the `_ori` lists made with Rainer's original scripts (low-SNR PSF), and adds `_ori` to the output names.
    - **H–J match (changed Dec 2026).** The match is one-to-one: an H and a J star are paired only if each is the other's nearest neighbour within `max_sep` = 80 mas. Before, one J star could be assigned to two H stars.

4. `hst_gaia_alignment.py`

   >  `hst_photometry.py` I intruced the ZP calculation and calibration inside the alignment script.
   > For the ZP calculation a function is called ``from hst_irZP import get_vegazp``. This escripts is in */Users/amartinez/Desktop/pythons_imports/hst_irZP.py*

5. `hst_relative_alignment.py`. This calculate the relative proper motions (using one of the epochs as reference frame). Also calculates the ZP with ``from hst_irZP import get_vegazp``

    - Set `matching_lists = 1` and `red_techn = 'other'` to read the H–J lists from step 3 (`hst_<zone>_epoch<epoch>_HJ.txt`). Use `red_techn = 'Original'` for the `_ori` lists. `matching_band` sets the second band (`'J'` by default, or `'Paβ'`).
    - With `matching_lists = 0` the script reads `hst_ep<epoch>_f<band>_drz_stars160w.txt`, an older naming of the StarFinder lists, **not** the output of step 2.
    - **Epoch matching (changed Dec 2026).** Before the alignment, the two epochs are matched like this:
        1. The full lists are used, before the `J < 99` cut, so a star without a J counterpart cannot drop out and let a faint neighbour take its place.
        2. The median offset between the two epochs' coordinates is measured and removed (about +4 mas in RA and −48 mas in Dec for G028.20-00.05).
        3. Only pairs that are each other's nearest neighbour within `max_sep` = 50 mas are kept.
        4. The `J < 99` and position-error cuts are then applied to the pairs.

      The script prints the offset and the number of pairs. Before this change, some bright stars were paired with a faint neighbour, which showed up as huge magnitude differences between the epochs. Stars that still change by more than 1 mag in H and also change in J are probably real variables.

## Re-running lists made before the Dec 2026 fixes

1. `astrophot_noAlig.pro` for F160W and F110W, both epochs (new noise map).
2. `hst_filter_matching.py` with `red_ori = 0` (overwrites the `_HJ.txt` and `calib_` files).
3. `hst_relative_alignment.py` with `matching_lists = 1` and `red_techn = 'other'`.


## Completenss

We run completeness test bases on Lucia´s scripts for JWST

1. `completeness_hst.pro`
Inyect and restore simulated stars of differente maginitude. 
>There is a loop inside to run al the maginitude in a row, i thimk? or maybe I run it in parlle with `j-parallel` procedure? I can not remember now. HOWEVER, If I did not, it is easyllt parellizable
 
2. `completenss_map.pro`
Generates the plots based on the detected stars from previous scripts.