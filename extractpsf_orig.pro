PRO EXTRACTPSF_orig

; ============================================================
; Loop version of EXTRACTPSF_orig.
; Runs the working single-image PSF extraction for
; filters f160w and f110w, epochs 1 and 2.
;
; The HST visit directories have non-predictable names, e.g.
;   .../SOMA_HST_pms_variability/G028.20-00.05/epoch1/hst_14494_11_wfc3_ir_f110w_id4011/
; They are resolved by wildcard:
;   .../SOMA_HST_pms_variability/<zone>/epoch<epoch>/hst_*f<filter>*/
; and the drizzled image is assumed to be
;   <visit_directory>/<visit_directory_name>_drz.fits
;
; All products are written to the same folder as those of EXTRACTPSF_GUI_noAlig,
;   .../sf/results/<zone>/f<filter>/epoch<epoch>/tmp/
; with the suffix _ori. The PSF is psf_<filter>ep<epoch>_ori.fits
; ============================================================

; zone = 'G028.20-00.05'

; filters = ['110w', '160w']

zones = [ 'AFGL5180','G028.20-00.05', 'G032.03+00.05', 'G35.2-0.74N', 'G339.88-01.26','IRAS07299-1651', 'IRAS16562-3959']
filters = ['160w', '110w', '128n', '164n']

epochs = ['1', '2']

; zones = [ 'G028.20-00.05']
; epochs = ['1', '2']
; filters = ['160w']
; filters = ['110w']


; --- Fixed parameters (unchanged from the working version) ---

ZP = 25.0 ; random ZP
maskrad = 41
nrad = 4

; minimum mag difference and distance for secondary stars near
; reference stars
delta_mag = 5.
delta_r = 10
nref_max = 21 ; max number of PSF reference stars: result not significantly sensitive to this parameter

; Parameters that need to be edited frequently
min_correlation = 0.7 ; high correlation threshold is importante to avoid detecting saturated or corrupted sources
psf_fwhm = 2.0 ; very approximate value
unweighted = 1 ; If 1, then use unweighted median of the stars that are selected to represent the PSF

; Parameters for PSF estimation and StarFinder
; ------------------------------------------------

correl_mag = 4.0 ; as far as I remember this parameter is not very important
deblend = 0      ; deblend close stars?
deblost = 0      ; try to deblend stars that appear to deviate from PSF shape (i.e. they appear to be merged)
niter = 2        ; 2 iterations are standard
rel_thresh = 1   ; use relative threshold for source detection (i.e. sigmas) 
guide_x = ""     ; completely irrelevant, but necessary for our StarFinder version
guide_y = ""     ; completely irrelevant, but necessary for our StarFinder version
back_box = maskrad           ; radius for estimation of background 
psf_size = 2*maskrad+1

FOR zne = 0, N_ELEMENTS(zones)-1 DO BEGIN

    zone = zones[zne]

FOR flt = 0, N_ELEMENTS(filters)-1 DO BEGIN

    filter = filters[flt]

    FOR i = 0, N_ELEMENTS(epochs)-1 DO BEGIN
       background = !NULL
       epoch = epochs[i]

       ; --- Resolve the visit directory and the drizzled image ---
       base = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/SOMA_HST_pms_variability/' + zone + '/epoch' + epoch + '/'
       dirs = FILE_SEARCH(base + 'hst_*f' + filter + '*', /TEST_DIRECTORY, COUNT = ndir)

       IF ndir EQ 0 THEN BEGIN
           PRINT, 'EXTRACTPSF_orig: no directory found for filter f' + filter + ' epoch ' + epoch
           PRINT, 'EXTRACTPSF_orig: pattern was ' + base + 'hst_*f' + filter + '*'
           CONTINUE
       ENDIF

       IF ndir GT 1 THEN BEGIN
           PRINT, 'EXTRACTPSF_orig: WARNING, ' + STRTRIM(ndir,2) + ' directories match filter f' + filter + ' epoch ' + epoch + '; using the first:'
           FOR k = 0, ndir-1 DO PRINT, '    ' + dirs[k]
       ENDIF

       path = dirs[0] + '/'
       visit = FILE_BASENAME(dirs[0])
       nam = '/' + visit + '_drz'
       imfile = path + nam + '.fits'

       IF NOT FILE_TEST(imfile) THEN BEGIN
           PRINT, 'EXTRACTPSF_orig: file not found: ' + imfile
           stop
           CONTINUE
       ENDIF

       ; create tmp directory if necessary
       ; (same folder as EXTRACTPSF_GUI_noAlig; the names end in _ori)
       tmpdir = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/sf/results/' + zone + '/f' + filter + '/epoch' + epoch + '/tmp/'
       IF NOT FILE_TEST(tmpdir, /DIRECTORY) THEN FILE_MKDIR, tmpdir

       PRINT, 'EXTRACTPSF_orig: epoch ' + epoch + ' filter f' + filter + ' -- reading ' + imfile

       im = readfits(path + nam + '.fits',header,EXT=1) ;careful here! check the extension!
       good = where(FINITE(im),complement=isnan)
       im[isnan] = 0
       ; Poisson noise in e/s (the image is in e/s, so the exposure time is needed).
       ; Pixels without data, or <= 0, get a huge noise, i.e. ~zero weight: StarFinder weights
       ; by 1/noise^2 and noise = 0 would become a weight ~1e15 times that of a bright pixel.
       header0 = headfits(imfile)
       exp = sxpar(header0,'EXPTIME')
       noise = sqrt(abs(im*exp))/exp
       nodata = where(im le 0, n_nodata)
       if n_nodata gt 0 then noise[nodata] = 1e10
       writefits, tmpdir + 'im_ori.fits', im;/COMPRESS
       writefits, tmpdir + 'noise_ori.fits', noise;/COMPRESS
       sz = size(im)
       n1 = sz[1]
       n2 = sz[2]
       support = replicate(0,n1,n2)
       support[good] = 1

; 1) First estimate of PSF
; detect PSF reference sources automatically
; ----------------------------
       threshold = 100. * median(sqrt(im[where(im gt 0)])) ; same level as before the noise map was corrected
       background = estimate_background(im,back_box)
       search_objects, im, LOW_SURFACE = background, threshold, $
                       PRE_SMOOTH = 0, MINIF = 1, $ ;THIS WAS CHANGED PRE_SMOOTH AND MINIF. DEFAULTS WERE 1 AND 2.
                       n, x, y, f
       good = where(f gt 0,n)
       x_psf = x[good]
       y_psf = y[good]
       f_psf = f[good]
       print, 'using '+ strn(n) + ' PSF reference stars.'

       IF n EQ 0 THEN BEGIN
           PRINT, 'EXTRACTPSF_orig: no PSF reference stars detected for f' + filter + ' epoch ' + epoch + '; skipping.'
           CONTINUE
       ENDIF

       debug = 0
       iter = 1                        ; more iterations do not necessarily make it better
       mindist = 10 ; THIS WAS 2, BUT WORKS AT 30. WORKED AT 10 FOR G28
       ; Use Gaussian PSF
       psf = psf_gaussian(NPIXEL=psf_size,FWHM=psf_fwhm,/NORMALIZE,/DOUBLE)
       threshold = 100.0
       PSFMAKER, x_psf, y_psf, x, y, f, im, noise, nrad, FOVMASK = fov_mask, PSF=psf,  BACKGROUND=background, DEBUG = debug, ITER = iter, MINDIST = mindist, NOISE_PSF = psf_sigma, MASKRAD = maskrad, UNWEIGHTED=unweighted, TMPDIR = tmpdir, LOCAL_SKY=local_sky, USE_CENTROID=use_centroid, oversamp = oversamp;, THRESHOLD=threshold

       mmm, psf*1e7, skymod, skysigma , skyskew ; scaled up: MMM fails on normalised PSFs (see psfmaker.pro)
       skymod = skymod/1e7
       psf = psf - skymod
       neg = where(psf lt 0,count)
       if (count gt 0) then  psf[neg] = 0
       psf = circ_mask(psf, maskrad, maskrad, maskrad)
       psf = psf/total(psf)  ; normalization of PSF
       writefits, tmpdir + 'tmppsf_ori.fits', psf
       ;STOP
       ; Run StarFinder and iterate search for PSF reference stars and PSF extraction
       ; --------------------------------------------------------------------------

       Threshold = [5., 5.] ;THIS WAS 1, WORKS WITH 5.
       estim_bg = 1
       starfinder, im, psf, X_BAD=x_bad, Y_BAD = y_bad, $
             BACKGROUND = background, BACK_BOX = back_box, $
                          threshold, REL_THRESHOLD = rel_thresh, /PRE_SMOOTH, $
             NOISE_STD = noise, min_correlation, $
             CORREL_MAG = correl_mag, INTERP_TYPE = 'I', $
             ESTIMATE_BG = estim_bg, DEBLEND = deblend, DEBLOST = deblost, $
             N_ITER = niter, SILENT=1, $
             GUIDE_X = guide_x, GUIDE_Y = guide_y, $
             SV_SIGMA_R = 0.0085, SV_SIGMA_A= 0.0050, $
             x, y, f, sx, sy, sf, c, STARS = stars, $
             LOGFILE = logfilename, /CUBIC;, /NO_SLANT
       writefits, tmpdir + 'stars_ori.fits', stars
       writefits, tmpdir + 'bg_ori.fits', background

       IF N_ELEMENTS(f) EQ 0 THEN BEGIN
           PRINT, 'EXTRACTPSF_orig: StarFinder found no sources for f' + filter + ' epoch ' + epoch + '; skipping.'
           CONTINUE
       ENDIF

       ; save stars for use in PSFMAKER
       x_stars = x
       y_stars = y
       f_stars = f

; 2) PSF extraction
; ---------------------

       mag = ZP - 2.5 * alog10(f)
       ord = sort(mag)
       mag = mag[ord]
       x = x[ord]
       y = y[ord]
       x_psf = x
       y_psf = y
       mag_psf = mag
       ISOLATED_STARS, x, y, mag, x_psf, y_psf, mag_psf, delta_mag, delta_r, ind_iso
       x = x[ind_iso]
       y = y[ind_iso]
       f = f[ind_iso]
       mag = mag[ind_iso]
       ord = sort(mag)
       mag = mag[ord]
       x = x[ord]
       y = y[ord]
       f = f[ord]
       n_iso = n_elements(ind_iso)
       print, 'Found ' + strn(n_iso) + ' isolated stars.'

       IF n_iso EQ 0 THEN BEGIN
           PRINT, 'EXTRACTPSF_orig: no isolated stars for f' + filter + ' epoch ' + epoch + '; skipping.'
           CONTINUE
       ENDIF

       ; Avoid masked sources or sources near edges
       ; Valid reference sources
       ; are those sources that are contained
       ; in field of view (at least to psf_frac part)
       psf_frac = 0.9
       boxhw = psf_size/2
       dummy = replicate(1,psf_size,psf_size)
       dummy = circ_mask(dummy,boxhw,boxhw,maskrad)
       npix_psf = total(dummy)
       valid_ref = replicate(1,n_iso)

       sub_arrays, support, round(x), round(y), psf_size, psffovs, psfmasks
       for iref = 0, n_iso-1 do begin
          tmpmask = psfmasks[*,*,iref]*psffovs[*,*,iref]
          dummy = circ_mask(tmpmask,boxhw,boxhw,maskrad)
          if total(dummy) lt round(psf_frac*npix_psf) then begin
             valid_ref[iref] = 0
          endif
       endfor
       acceptref = where(valid_ref gt 0, nref_accept,complement=reject)

       IF nref_accept EQ 0 THEN BEGIN
           PRINT, 'EXTRACTPSF_orig: no valid reference stars for f' + filter + ' epoch ' + epoch + '; skipping.'
           CONTINUE
       ENDIF

       x = x[acceptref]
       y = y[acceptref]
       f = f[acceptref]
       up = (nref_max < nref_accept) - 1

       x_psf = x[0:up]
       y_psf = y[0:up]
       f_psf = f[0:up]

; make map of point sources with Gaussian PSFs (helpful for extremely
; crowded fields)
; -------------------------------------------------------------
       refim = image_model(x_psf,y_psf,f_psf,n1,n2,psf)
       writefits, tmpdir + 'psfstars_ori.fits', refim

       iter = 1
       oversamp = 1
       use_centroid = 0
       debug = 0
       PSFMAKER, x_psf, y_psf, x_stars, y_stars, f_stars, im, noise, nrad, FOVMASK = fov_mask, PSF=psf,  BACKGROUND=background, DEBUG = debug, ITER = iter, MINDIST = mindist, NOISE_PSF = psf_noise, MASKRAD = maskrad, UNWEIGHTED=unweighted, TMPDIR = tmpdir, LOCAL_SKY=1, oversamp = oversamp, USE_CENTROID=use_centroid, THRESHOLD=threshold

       sz = size(psf)
       n1 = sz[1]
       n2 = sz[2]
       mid =  n1/2
       psf = circ_mask(psf, mid, mid, maskrad)
       psf = psf/total(psf)  ; normalization of PSF

       ; Final products, one per epoch and filter combination
       writefits, tmpdir + 'psf_'+filter+'ep'+epoch+'_ori.fits', psf;/COMPRESS
       writefits, tmpdir + 'psf_sigma_'+filter+'ep'+epoch+'_ori.fits', psf_noise/total(psf);/COMPRESS

       print, 'FINITO epoch: ', epoch, ' filter: ', filter

    endfor ; this is for the epochs
  endfor ; this is for the filters
endfor ; this is for the zones

END