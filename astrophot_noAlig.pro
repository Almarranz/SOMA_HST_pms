PRO ASTROPHOT_noAlig, zone, filter, epoch

; zone = 'G028.20-00.05'
; filter = '160w'
; filter = '110w'
; filter = '128n'


; epoch = '2'
epochs = ['1', '2']
; epochs = ['1']
; filters = ['160w', '110w', '128n', '164n']
; filters = ['128n', '164n']
; filters = ['160w']
filters = ['160w','110w']

zones = [ 'AFGL5180','G028.20-00.05', 'G032.03+00.05', 'G35.2-0.74N', 'G339.88-01.26','IRAS07299-1651', 'IRAS16562-3959']
; zones = ['IRAS16562-3959']
; zones = [ 'AFGL5180']


FOR z = 0, N_ELEMENTS(zones)-1 DO BEGIN
   zone = zones[z]

    For flt = 0, N_ELEMENTS(filters)-1 DO BEGIN
    
        filter = filters[flt]
        
        FOR i = 0, N_ELEMENTS(epochs)-1 DO BEGIN
            ;epoch = epochs[i]
            background   = !NULL
            epoch = epochs[i]
            base = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/SOMA_HST_pms_variability/'+ zone +'/epoch'+ epoch +'/'
            
            pattern = base + 'hst_*' + filter + '*'
            paths = FILE_SEARCH(pattern, /TEST_DIRECTORY)
            path = paths + '/'
            
            pruebas = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/sf/pruebas/'
            tmpdir = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/sf/results/'+ zone +'/f'+ filter +'/epoch'+ epoch +'/tmp/'
            results = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/sf/results/'+ zone +'/f'+ filter +'/epoch'+ epoch +'/'
            nam = FILE_BASENAME(path) + '_drz
            print, path
            print, nam
              ; create tmp directory if necessary
            ;   if not(FILE_TEST(path + 'tmp')) then FILE_MKDIR, path + 'tmp'
              if not(FILE_TEST(results + 'tmp')) then FILE_MKDIR, results + 'tmp'
              
            
            ;   psf = readfits(path + 'psf_'+filter+'.fits') ;use Rainer's PSF worst case scenerio. psf = readfits(path + 'psf_'+filter+'_rainer.fits')
              psf = readfits(tmpdir + 'psf_gui_' + filter + 'ep'+epoch+'.fits') ;use Rainer's PSF worst case scenerio. psf = readfits(path + 'psf_'+filter+'_rainer.fits')
            
              ; load image and noise map
            ;   im = readfits(path + nam + '.fits',header,EXT=0) ;careful here! check the extension!
              im = readfits(path + nam + '.fits',header,EXT=1) ;careful here! check the extension!
              good = where(FINITE(im),complement=isnan, ncomplement=n_nan)
              if n_nan gt 0 then im[isnan] = 0
;               noise = sqrt(im)
              
              im_ext0 = readfits(path + nam + '.fits',header0,EXT=0)
              exp = sxpar(header0,'EXPTIME')
              noise = sqrt(abs(im*exp))/exp
              ; Pixels without data (NaN set to 0 above) have noise = 0 here. StarFinder weights
              ; each pixel by 1/noise^2 and turns noise = 0 into a weight ~1e15 times that of the
              ; brightest pixel (fitstars.pro, fs_weights), so these pixels dominate any fit box
              ; that touches them (wrong fluxes for stars near the footprint edges).
              ; Give them a huge noise instead, i.e. ~zero weight.
              ; NOTE: real pixels close to 0 still get a small noise (large weight). They are few
              ; in F160W/F110W but thousands in F128N/F164N, where the sky is faint. Adding the
              ; read noise to this map would solve that.
              nodata = where(noise le 0, n_nodata)
              if n_nodata gt 0 then noise[nodata] = 1e10
            ;   noise = READFITS(path + nam + '.fits',header, EXT=2)
            ;   writefits, path + 'im.fits', im, /COMPRESS
            ;   writefits, path + 'noise.fits', noise, /COMPRESS
             
              writefits, tmpdir + 'im.fits', im
              writefits, tmpdir + 'noise.fits', noise
             
              sz = size(im)
              n1 = sz[1]
              n2 = sz[2]
            
            ; Settings for StarFinder you are most likely to 
            ; want to play with
            ; these parameters apply to the final StarFinder run
            ; not to PSF extraction
            ; Note that the thesholds are set very low, to 0.5 sigma (lower is
            ; probably even possible)
            ; This means that our simple noise map overestiamtes the actual uncertainties
            ; ------------------------------------------------
            
              sf_thresh = [6.,6.]
;               sf_thresh = [1.,1.]
              back_box = 20
              deblend = 0
              deblost = 0
              compbg = 1
              posbg = 1
            
            ; Apart from the sigma threshold (sf_thresh), the correlation threshold is the most important parameter
            ; for values close to 1 you may lose real point sources
            ; for small values (~0.7) you will pick up spurious sources in the
            ; regionwhere the diffuse emission is high
            ; With 0.9 you still pick up sources in the region of diffuse emission
            ; 0.90 for the fields with no diffuse emission (listed here), 0.95 for the fields with diffuse emission (all the others)
             if total(zone eq ['G028.20-00.05', 'G032.03+00.05']) gt 0 then min_correlation = 0.90 else min_correlation = 0.94
            
            
            ; General settings for StarFinder
            ; --------------------------
            
              correl_mag = 4
              niter = 2
              rel_thresh = 1
              guide_x = ""
              guide_y = ""
            
            
            ; StarFinder run
            ;####################
            
              starfinder, im, psf, X_BAD=xbad, Y_BAD = ybad, $
                    BACKGROUND = background, BACK_BOX = back_box, $
                    sf_thresh, REL_THRESHOLD = rel_thresh, /PRE_SMOOTH, $
                    NOISE_STD = noise, min_correlation, $
                    CORREL_MAG = correl_mag, INTERP_TYPE = 'I', $
            	ESTIMATE_BG = compbg, DEBLEND = deblend, DEBLOST = deblost, $
                    N_ITER = niter, SILENT=0, $
            	GUIDE_X = guide_x, GUIDE_Y = guide_y, $
            	SV_SIGMA_R = 0.0085, SV_SIGMA_A= 0.0050, $
                  	x, y, f, sx, sy, sf, c, STARS = stars, $
                    LOGFILE = logfilename, /CUBIC, $
                    XBAD = xbad, YBAD = ybad, POSBG = posbg
            
              writefits, tmpdir + STRMID(nam,0,100) + '_stars'+filter+'.fits', stars, header
              writefits, tmpdir + STRMID(nam,0,100) + '_bg'+filter+'.fits', background, header
              writefits, tmpdir + STRMID(nam,0,100) + '_resid'+filter+'.fits', im-stars-background, header
              subtracted = im-stars
              writefits, tmpdir + STRMID(nam,0,100) + '_subtracted'+filter+'.fits', subtracted, header
              
            ;   writefits, path + STRMID(nam,3,100) + '_stars'+filter+'.fits', stars, header, /COMPRESS
            ;   writefits, path + STRMID(nam,3,100) + '_bg'+filter+'.fits', background, header, /COMPRESS
            ;   writefits, path + STRMID(nam,3,100) + '_resid'+filter+'.fits', im-stars-background, header, /COMPRESS
            ;   subtracted = im-stars
            ;   writefits, path + STRMID(nam,3,100) + '_subtracted'+filter+'.fits', subtracted, header, /COMPRESS
            ;   
              ; save list
              ; select stars in region with more than covfrac coverage
              nstars = n_elements(f)
            
            ;   openw, outp, results + STRMID(nam,0,100) + '_stars'+filter+'.txt', /get_lun
              openw, outp, results + 'hst_' + zone + '_epoch' + epoch + '_stars_f'+filter+'.txt', /get_lun
              printf, outp, 'x y f sx sy sf c'
              for s = 0, nstars-1 do begin
               xi = round(x[s]) & yi = round(y[s])
               printf, outp, format='(7f13.3)', x[s], y[s], f[s], sx[s], sy[s], sf[s], c[s]
              endfor
              free_lun, outp

              ; save the sf_thresh and min_correlation used for this list. completeness_hst.pro reads them from here
              openw, outs, tmpdir + 'sf_params_' + zone + '_' + filter + '_' + epoch + '.txt', /get_lun
              printf, outs, 'sf_thresh ' + strjoin(strtrim(string(sf_thresh, format='(f12.5)'),2), ' ')
              printf, outs, 'min_correlation ' + strtrim(string(min_correlation, format='(f12.5)'),2)
              free_lun, outs

              ; save a ds9 region file with the detected sources (green circles, radius in pixels)
              ; StarFinder positions start at 0 and ds9 image coordinates start at 1, hence the +1
              reg_radius = 3
              openw, outr, tmpdir + 'hst_' + zone + '_epoch' + epoch + '_stars_f'+filter+'.reg', /get_lun
              printf, outr, '# Region file format: DS9 version 4.1'
              printf, outr, 'global color=green width=1'
              printf, outr, 'image'
              for s = 0L, nstars-1 do begin
               printf, outr, format='("circle(",f0.3,",",f0.3,",",i0,")")', x[s]+1, y[s]+1, reg_radius
              endfor
              free_lun, outr
            
            ; make map of point sources with Gaussian PSFs (helpful for extremely
            ; crowded fields)
            ; -------------------------------------------------------------
            ;   readcol, path + STRMID(nam,3,100) + '_stars'+filter+'.txt', x, y, f
              readcol, results + 'hst_' + zone + '_epoch' + epoch + '_stars_f'+filter+'.txt', SKIPLINE =1, Format ='A,A,A,A,A,A'
              x=float(x)
              y=float(y)
              f=float(f)
              dat = ptr_new({X_size: 10, Y_size: 10, Sigma_x: 1.0, Sigma_y: 1.0, Angle: 0.0})
;               im = image_model(x,y,f,n1,n2,'gaussian', dat)
              im = image_model(x, y, f, n1, n2, psf)
            ;   writefits, path + STRMID(nam,3,100) + '_map'+filter+'.fits', im, /COMPRESS
              writefits, tmpdir +  'hst_' + zone + '_epoch' + epoch +'_map'+filter+'.fits', im 
            
            
              print, 'Finished ' + nam + '.'
    
     endfor ; this is for the epochs
   endfor ; this is for the filters
 endfor ; this is for the zone

END