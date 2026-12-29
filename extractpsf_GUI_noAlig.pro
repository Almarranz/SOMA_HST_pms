; Reproduce a StarFinder XPsf_Extract GUI PSF extraction from the command line.
; The clicked-star coordinates below are for G028.20-00.05, epoch 1, F160W.

PRO EXTRACTPSF_GUI_noAlig, zone, filter, epoch

  
  ; Command-line defaults for this GUI extraction.
;   zone = 'G028.20-00.05'
;   filter = '160w'
;   filter = '110w'
;   filter = '128n'
;   filter = '164n'
;   epoch = '1'
epochs = ['1', '2']
; epochs = ['1']
; filters = ['160w', '110w', '128n', '164n']

; filters = ['160w']
; filters = ['128n', '164n']
; filters = ['128n']
filters = ['160w', '110w']

; zones = [ 'AFGL5180','G028.20-00.05', 'G032.03+00.05', 'G35.2-0.74N', 'G339.88-01.26','IRAS07299-1651', 'IRAS16562-3959']
; zones = [ 'IRAS16562-3959']
zones = [ 'G35.2-0.74N']


FOR z = 0, N_ELEMENTS(zones)-1 DO BEGIN
   zone = zones[z]

    For flt = 0, N_ELEMENTS(filters)-1 DO BEGIN
    
        filter = filters[flt]
        
        FOR i = 0, N_ELEMENTS(epochs)-1 DO BEGIN
           epoch = epochs[i]
        
        
          base = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/' + $
                 'SOMA_HST_pms_variability/' + zone + '/epoch' + epoch + '/'
          pattern = base + 'hst_*' + filter + '*'
          paths = FILE_SEARCH(pattern, /TEST_DIRECTORY)
        
          IF (N_ELEMENTS(paths) NE 1) OR (paths[0] EQ '') THEN $
            MESSAGE, 'Expected one image directory matching: ' + pattern
        
          path = paths[0] + '/'
          nam = FILE_BASENAME(paths[0]) + '_drz'
          filename = path + nam + '.fits'
        
          tmpdir = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/sf/results/' + $
                   zone + '/F' + filter + '/epoch' + epoch + '/tmp/'
          IF NOT FILE_TEST(tmpdir, /DIRECTORY) THEN FILE_MKDIR, tmpdir
        
          ; HST drizzled image: SCI is extension 1, WHT is extension 2.
          im = READFITS(filename, header_sci, EXT=1)
;           noise = READFITS(filename, header_wht, EXT=2)
          
          good = where(FINITE(im),complement=isnan)
          im[isnan] = 0
;           noise = sqrt(im)
;           Testing this new estimation of the noise
          im_ext0 = readfits(filename,header0,EXT=0)
          exp = sxpar(header0,'EXPTIME')
          noise = sqrt(abs(im*exp))/exp
          ; Pixels without data, or <= 0, get a huge noise, i.e. ~zero weight, as in the other scripts.
          ; This only affects the saved noise map: PSF_EXTRACT does not use the noise.
          nodata = where(im le 0, n_nodata)
          if n_nodata gt 0 then noise[nodata] = 1e10
          

          ; NOTE: for this product WHT is an effective-exposure/weight map, not a
          ; per-pixel noise standard-deviation map.  PSF_EXTRACT does not use it;
          ; it is read and saved here as requested for downstream use.
        
          bad = WHERE(FINITE(im) EQ 0, n_bad)
          IF n_bad GT 0 THEN im[bad] = 0.0
        
          ; Exact coordinates printed by the successful XPsf_Extract GUI session.
        ;   x_psf = [464L, 578L, 1146L, 298L, 557L, 452L, 672L, 873L, 464L, 564L]
        ;   y_psf = [814L, 901L, 750L, 712L, 490L, 191L, 649L, 795L, 411L, 1104L]
           
;           threshold = 5. * median(noise[where(noise gt 0)])
;           threshold = .1 * median(noise[where(noise gt 0)])

          
          back_box = 21
          maskrad = 40
          psf_size = maskrad*2 + 1
          background = estimate_background(im, back_box)
          resid = im - background

          ; Robust noise, only from pixels with data
          valid = where(im ne 0)
          sigma = 1.4826 * median(abs(resid[valid] - median(resid[valid])))
          threshold = 5.0*sigma

          ; No MINIF: with MINIF = 2 the positions are rounded to even pixels
          ; and companions closer than ~4 pixels are not seen
          search_objects, im, LOW_SURFACE = background, threshold, PRE_SMOOTH = 1, n, x, y, f
          good = where(f gt 0, n)
          x_all = x[good]
          y_all = y[good]
          f_all = f[good]    ; sorted by SEARCH_OBJECTS, brightest first
          mag_all = 25 - 2.5 * alog10(f_all)
          print, 'Detected sources: ', n

          ; 1) isolated stars
          delta_mag = 5
          delta_r = 10
          ISOLATED_STARS, x_all, y_all, mag_all, x_all, y_all, mag_all, delta_mag, delta_r, ind_iso
          x_psf = x_all[ind_iso]
          y_psf = y_all[ind_iso]
          f_psf = f_all[ind_iso]

          ; 2) at least 90% of the PSF box must have data
          support = float(im ne 0)
          sub_arrays, support, x_psf, y_psf, psf_size, fov, inside
          keep = where(total(total(fov*inside, 1), 1) ge 0.9*psf_size^2, n_keep)
          if n_keep lt 5 then MESSAGE, 'Fewer than 5 PSF stars away from the edges.'
          x_psf = x_psf[keep]
          y_psf = y_psf[keep]
          f_psf = f_psf[keep]

          ; 3) remove sources wider or narrower than the brightest stars (knots, blends, bad pixels)
          fw = fltarr(n_keep)
          for s = 0, n_keep-1 do fw[s] = peak_fwhm(resid, X = x_psf[s], Y = y_psf[s], MAG = 3, /CUBIC)
          fw_ref = median(fw[0:(20 < n_keep)-1])
          keep = where(abs(fw/fw_ref - 1) lt 0.2, n_keep)
          if n_keep lt 5 then MESSAGE, 'Fewer than 5 PSF stars with a consistent FWHM.'

          ; 4) brightest ones
          n_psf = 20 < n_keep
          x_psf = x_psf[keep[0:n_psf-1]]
          y_psf = y_psf[keep[0:n_psf-1]]
          f_psf = f_psf[keep[0:n_psf-1]]

          ; 5) other sources inside the PSF radius, for PSF_EXTRACT to subtract
          near = bytarr(n)
          is_psf = bytarr(n)
          for s = 0, n_psf-1 do begin
            d = sqrt((x_all - x_psf[s])^2 + (y_all - y_psf[s])^2)
            near = near or (d le maskrad)
            is_psf = is_psf or (d le 3)
          endfor
          sec = where(near and (is_psf eq 0), n_sec)
          x_secondary = !NULL
          y_secondary = !NULL
          if n_sec gt 0 then x_secondary = x_all[sec]
          if n_sec gt 0 then y_secondary = y_all[sec]

          sz = size(im)
          n1 = sz[1]
          n2 = sz[2]
          psf_fa = psf_gaussian(NPIXEL=41,FWHM=3,/NORMALIZE,/DOUBLE)
          
          print, N_ELEMENTS(x_psf)
          
          refim = image_model(x_psf,y_psf,f_psf,n1,n2,psf_fa)
          writefits, tmpdir + 'psfstars.fits', refim
        ;   stop
          
          
          
          ; GUI values reported in the terminal output.
          n_fwhm_back = 9.0
          n_fwhm_fit = 2.0
        
          psf = !NULL
          psf_fwhm = !NULL
          background = !NULL
        
          ; This is the same underlying routine the XPsf_Extract widget calls.
          PSF_EXTRACT, x_psf, y_psf, x_secondary, y_secondary, im, $
                       psf_size, psf, psf_fwhm, background, $
                       N_FWHM_BACK=n_fwhm_back, N_FWHM_FIT=n_fwhm_fit, $
                       INTERP_TYPE='I', /UNWEIGHTED, /NORM_MAX, $
                       N_FWHM_MATCH=1, N_WIDTH=3, MAG_FAC=2
        
          IF TOTAL(psf) LE 0 THEN MESSAGE, 'PSF_EXTRACT returned a non-positive PSF.'
           mid =  n1/2
           print,mid
           
           ; Optional GUI-equivalent halo smoothing
        do_halo_smooth = 1
        ;do_halo_smooth = 0
        
        IF do_halo_smooth THEN BEGIN
           sz_psf = size(psf)
           min_psf_size = min([sz_psf[1], sz_psf[2]])
        
           ; Same defaults used by XPsf_Smooth:
           ; for a 41x41 PSF: r0=10, radial width=5, angular width=22.5 deg.
           r0 = round(float(min_psf_size)/4.0)
           r_width = round(float(r0)/2.0)
           a_width = 22.5 * !pi / 180.0
        
           psf = halo_smooth(psf, r0, $
                             R_WIDTH=r_width, A_WIDTH=a_width, $
                             R_EXP=2, A_EXP=3)
        
           ; Restore unit-flux normalization after smoothing.
        ;    psf = psf / total(psf)
        ENDIF
        
          sz = size(psf)
          n1 = sz[1]
          n2 = sz[2]
          mid =  n1/2
        ;  mmm, psf, skymod, skysigma , skyskew
        ;  psf = psf - skymod
        ;  neg = where(psf lt 0)
        ;  psf[neg] = 0
          psf = circ_mask(psf, mid, mid, maskrad)  
        
         psf = psf/total(psf)  ; normalization of PSF
          
          WRITEFITS, tmpdir + 'psf_gui_' + filter + 'ep'+epoch+'.fits', psf
          WRITEFITS, tmpdir + 'background_gui_' + filter + '.fits', background
          WRITEFITS, tmpdir + 'noise_wht_' + filter + '.fits', noise
        
          PRINT, 'PSF written to: ', tmpdir + 'psf_gui_' + filter + '.fits'
;           PRINT, 'PSF written to: ', tmpdir + 'psf_' + filter + '.fits'
          PRINT, 'Measured PSF FWHM (pixels): ', psf_fwhm
        
    endfor ; this is for the epochs
  endfor ; this is for the filters
endfor ; this is for the zone

END
