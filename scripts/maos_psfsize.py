"""
Measure the PSF size (FWHM and ensquared energy width) from MAOS PSF outputs.

MAOS saves the time averaged PSFs as FITS files: evlpsfcl_{seed}_x{x}_y{y}.fits
(closed loop, one file per evaluation direction at field location x, y in
arcsec) and evlpsfol_{seed}.fits (open loop, field averaged). Each file holds
one PSF per wavelength with header keywords WVL (wavelength in m), DP (PSF
pixel size in arcsec), and SUM (total PSF intensity).

Two methods are provided:

- proc_psf(): numerical. The FWHM is from the azimuthal average and the
  ensquared energy width is interpolated from the ensquared energy curve, both
  computed with FFT by libaos denc().
- proc_psf_fit(): fit a Moffat (or Gaussian + Moffat) model with moffat_fit()
  and compute the FWHM (moffat_fwhm) and ensquared energy width
  (moffat_square_width) from the model.

proc_psfs() processes all the directions of a simulation folder, averaging
PSFs of multiple seeds, and caches intermediate results next to the PSF files
(*.fits.npz) that are reused while newer than the PSF file.

PSFs are read and averaged over seeds by maos_psfmean.average_psf(). The Moffat
models and fitting are in moffat_utils.py.

Requires libaos (scripts/libaos.py with aolib.so from the MAOS build), numpy,
scipy and astropy. natsort is optional.
"""
import os
from pathlib import Path
import numpy as np
import glob


from warnings import warn
import libaos as aos #this uses maos libaos.so
from maos_psfmean import average_psf, auto_crop_roi
from moffat_utils import moffat_fit, moffat_fwhm, moffat_square_width
try:
    from natsort import natsorted
except:
    natsorted=sorted
import re
def strip_prefix(strings):
    """
    Remove the common prefix, and then any leading underscores, from each string.

    Parameters
    ----------
    strings : list[str]

    Returns
    -------
    list[str]
        The input unchanged if it is empty.
    """
    if not strings:
        return strings

    prefix = os.path.commonprefix(strings)
    arr=[s[len(prefix):] for s in strings]
    arr = [s.lstrip("_") for s in arr]
    return arr
def strip_common(strings):
    """
    Shorten a list of file paths to the parts that differ, for use as labels.

    Removes, in order:
      1. the common directory path
      2. the common prefix of the remaining names
      3. the common suffix
      4. the longest substring common to all the names, replaced by "...",
         if it is longer than 5 characters

    Parameters
    ----------
    strings : list[str]

    Returns
    -------
    list[str]
    """
    def longest_common_substring(strings):
        """Return the longest substring common to all strings."""
        if not strings:
            return ""
    
        shortest = min(strings, key=len)
    
        for length in range(len(shortest), 0, -1):
            for start in range(len(shortest) - length + 1):
                sub = shortest[start:start + length]
                if all(sub in s for s in strings):
                    return sub
        return ""
    if not strings:
        return []

    # Remove common directory path
    paths = [Path(s) for s in strings]
    parent = os.path.commonpath([str(p.parent) for p in paths])

    names = []
    for p in paths:
        try:
            rel = p.relative_to(parent)
        except ValueError:
            # Different drives (Windows), fall back to filename
            rel = p.name
        names.append(str(rel))

    # Remove common prefix
    prefix = os.path.commonprefix(names)
    names = [n[len(prefix):] for n in names]

    # Remove common suffix
    rev_prefix = os.path.commonprefix([n[::-1] for n in names])
    suffix = rev_prefix[::-1]

    if suffix:
        names = [n[:-len(suffix)] for n in names]

    # Remove longest common middle substring
    middle = longest_common_substring(names)
    if len(middle)>5:
        names = [s.replace(middle, "...", 1) for s in names]

    return names    
# import maos_client
def rms(*args, **kargs):
    """
    Root mean square of the input.

    Parameters
    ----------
    *args : array_like
        A single array, or several values that are combined into one array.
    **kargs
        Passed to np.mean, e.g. axis.

    Returns
    -------
    The rms, sqrt(mean(|x|^2)). Complex input is supported.
    """
    if len(args) > 1:
        arr = np.array(args)
    else:
        arr = np.array(args[0])
    return np.sqrt(np.mean(np.real(arr * np.conj(arr)), **kargs))
def parse_header_float(headers, key):
    """
    Read a numerical keyword from a list of headers.

    Parameters
    ----------
    headers : list
        One header per PSF. Each is either a FITS header string made of
        80-character cards "KEY     = value / comment", or a dict mapping the
        key to a "value / comment" string.
    key : str
        The upper case keyword, e.g., 'DP', 'WVL' or 'SUM'.

    Returns
    -------
    np.ndarray
        The value from each header.

    Raises
    ------
    Exception
        If the value cannot be parsed (no '/' after the value).
    """
    res=[]
    for hh in headers:
        dp=''
        if isinstance(hh, str):
            s1=hh.find(f'{key} ')
            if s1!=-1:
                dp=hh[s1+10:]
            
        elif isinstance(hh, dict):
            dp=hh[key]
        if dp.find('/')==-1:
            warn(f'dp: {dp}')
            raise(Exception('Unable to parse header'))
        dp=float(dp[:dp.find('/')])
        res.append(dp)
    return np.stack(res)
def proc_psf_fit(fn, fn_cache=None, EEs=(0.5, 0.8), **kargs):
    """
    Read PSFs and compute their size by fitting a model with moffat_fit().

    The fitted models are cached in fn_cache and reused while the cache is
    newer than the (first) PSF file. The sizes are recomputed from the models
    every time.

    Parameters
    ----------
    fn : str or list[str]
        The PSF file, or a list of files to average (see average_psf()).
    fn_cache : str, optional
        The cache file (.npz). Defaults to fn+'.npz' for a single file. For a
        list of files no cache is used unless given.
    EEs : sequence of float
        Ensquared energy fractions.
    **kargs
        Passed to moffat_fit(), e.g., shape or alpha.

    Returns
    -------
    ress : ndarray, shape (nwvl, 1+len(EEs))
        Column 0 is the circularized FWHM (moffat_fwhm()). Column 1+i is the
        width of the square that encloses EEs[i] of the energy
        (moffat_square_width()). All in arcsec.
    dps : ndarray
        PSF pixel size (arcsec) for each wavelength.
    sums : ndarray
        Total PSF intensity for each wavelength.
    wvls : ndarray
        Wavelengths (micron).
    model : ndarray of object
        The fitted model for each wavelength.
    """
    if isinstance(fn, str):
        fn0=fn
        if fn_cache is None:
            fn_cache=fn0+'.npz' #cache results
    else:
        fn0=fn[0]
    #if fn_cache is None:
    #    print("Will not use cache for array if fn_cache is not set")
    skip=0
    if fn_cache and os.path.exists(fn_cache) and os.path.getmtime(fn_cache) > os.path.getmtime(fn0):
        try:
            data=np.load(fn_cache, allow_pickle=True)
            dps=data["dps"]
            wvls=data["wvls"]
            sums=data["sums"]
            model=data["model"]
            skip=1
        except Exception as e:
            print(f'Loading cached results from {fn_cache} failed: {e}')
            pass

    if skip==0:
        datas, headers=average_psf(fn)
        dps=parse_header_float(headers, 'DP') #pixel width
        wvls=parse_header_float(headers, 'WVL')*1e6 #wavelength, convert to micron
        sums=parse_header_float(headers, 'SUM') #total intensity
        nwvl=datas.shape[0]
        model=np.empty((nwvl), dtype=object)
        
        for iwvl in range(nwvl):
            #res=calc_fwhm_gaussian(datas[iwvl], dx=dps[iwvl])
            #res=maos_utils.print_psf_metrics(directory=f"{fd}/", x=-90, y=0, ee=50, seed=1)
            model[iwvl]=moffat_fit(datas[iwvl], name=fn0, **kargs)
        if fn_cache is not None:
            np.savez(fn_cache, dps=dps, sums=sums, wvls=wvls, model=model)
    #no longer caching ress
    nwvl=wvls.size
    ress=np.zeros((nwvl,1+len(EEs)))
    for iwvl in range(nwvl):
        ress[iwvl, 0]=moffat_fwhm(model[iwvl])*dps[iwvl] #FWHM
        #ress[iwvl, 1]=moffat_encircle_width(gamma[iwvl], alpha[iwvl], 0.5)*dps[iwvl] #EE-50 diameter
        #ress[iwvl, 2]=moffat_encircle_width(gamma[iwvl], alpha[iwvl], 0.8)*dps[iwvl] #EE-80 en-circled diameter
        for iEE in range(len(EEs)):
            ress[iwvl, 1+iEE]=moffat_square_width(model[iwvl], EEs[iEE])*dps[iwvl] #EE- en-squared width
            #ress[iwvl, 2+iEE*2]=moffat_slit_width(model[iwvl], EEs[iEE])*dps[iwvl] #EE- slit width
        
    return ress,dps,sums,wvls,model
def proc_psf(fn, fn_cache=None, EEs=(0.5, 0.8), **kargs):
    """
    Read PSFs and compute their size numerically with libaos denc().

    For each wavelength the PSF is shifted to put its center of gravity at the
    FFT center, then for r=0, 1, ..., nx/2-1 pixels:
      - azavg: the azimuthal average at radius r, normalized by the center value;
      - ensquare: the energy within a square of width 2r, normalized by the
        total PSF intensity (header SUM), so the energy scattered outside of
        the PSF image is accounted for.
    These are cached in fn_cache and reused while the cache is newer than the
    (first) PSF file. The sizes are interpolated from them every time.

    Parameters
    ----------
    fn : str or list[str]
        The PSF file, or a list of files to average (see average_psf()).
    fn_cache : str, optional
        The cache file (.npz). Defaults to fn+'.npz' for a single file. For a
        list of files no cache is used unless given.
    EEs : sequence of float
        Ensquared energy fractions.
    **kargs
        Not used. Accepted so that proc_psfs() can pass the same arguments to
        proc_psf() and proc_psf_fit().

    Returns
    -------
    ress : ndarray, shape (nwvl, 1+len(EEs))
        Column 0 is the FWHM, twice the radius where azavg drops to 0.5.
        Column 1+i is the width of the square that encloses EEs[i] of the
        energy. All in arcsec.
    dps : ndarray
        PSF pixel size (arcsec) for each wavelength.
    sums : ndarray
        Total PSF intensity for each wavelength.
    wvls : ndarray
        Wavelengths (micron).
    enc : ndarray of object
        For each wavelength a dict with 'r' (pixel), 'azavg', 'ensquare' and
        'enslit' (currently None).
    """
    if isinstance(fn, str):
        fn0=fn
        if fn_cache is None:
            fn_cache=fn0+'.npz' #cache results
    else:
        fn0=fn[0]
    #if fn_cache is None:
    #    print("Will not use cache for array if fn_cache is not set")
    skip=0
    if fn_cache and os.path.exists(fn_cache) and os.path.getmtime(fn_cache) > os.path.getmtime(fn0):
        try:
            data=np.load(fn_cache, allow_pickle=True)
            dps=data["dps"] #pixel scale
            sums=data["sums"] #total intensity
            wvls=data["wvls"] #wavelength 
            enc=data["enc"] #processed data
            r=enc[0]['r'] #check
            skip=1
        except Exception as e:
            print(f'Loading cached results from {fn_cache} failed: {e}')
            pass

    if skip==0:
        datas, headers=average_psf(fn)
        dps=parse_header_float(headers, 'DP') #pixel width
        wvls=parse_header_float(headers, 'WVL')*1e6 #wavelength, convert to micron
        sums=parse_header_float(headers, 'SUM') #total intensity
        nwvl=datas.shape[0]
        enc=np.empty((nwvl), dtype=object)
        
        for iwvl in range(nwvl):
            img, _=auto_crop_roi(datas[iwvl], total=sums[iwvl]) #enclose 90% of the total energy
            nx, ny=img.shape
            if nx!=datas[iwvl].shape[0]:
                print(f'size reduced from {datas[iwvl].shape[0]} to {nx}')
            aos.dshift2center(img, 0.5, 0.5) #make CoG at FFT zero frequency
            r=np.arange(0, nx/2, 1)
            azavg=aos.denc(img, r, -1, 0)
            azavg/=azavg[0]
            
            #enslit=(aos.denc(img, r*2, 2, 0)+aos.denc(img.T, r*2, 2, 0))/(2*sums[iwvl])
            enslit=None
            ensquare=aos.denc(img, r*2, 0, 0)/sums[iwvl];
            enc[iwvl]={'r':r, 'azavg':azavg, 'ensquare':ensquare, 'enslit':enslit}
        if fn_cache is not None:
            np.savez(fn_cache, dps=dps, sums=sums, wvls=wvls, enc=enc)
    #no longer caching ress
    nwvl=wvls.size
    ress=np.zeros((nwvl,1+len(EEs)))
    for iwvl in range(nwvl):
        azavg=enc[iwvl]['azavg']
        r=enc[iwvl]['r']
        ensquare=enc[iwvl]['ensquare']
        #enslit=enc[iwvl]['enslit']
        #np.interp require data to be ascending
        ress[iwvl, 0]=np.interp(0.5, azavg[::-1], r[::-1])*2*dps[iwvl] #FWHM
        for iEE in range(len(EEs)):
            ress[iwvl, 1+iEE]=np.interp(EEs[iEE], ensquare, r)*2*dps[iwvl] #Ensquared width
            #ress[iwvl, 2+iEE*2]=np.interp(EEs[iEE], enslit, r)*2*dps[iwvl] #Ensqlited width

    return ress,dps,sums, wvls,enc

def proc_psfs(fd, seeds=[1], use_fit=0, fdol=None,**kargs):
    """
    Compute the PSF size of all the evaluation directions in a MAOS output
    folder.

    The closed loop PSFs evlpsfcl_{seed}_x{x}_y{y}.fits are found in fd for the
    first seed. For each direction, and for the open loop PSF
    evlpsfol_{seed}.fits in fdol, the PSFs of all seeds are averaged before
    being processed by proc_psf() (use_fit=0) or proc_psf_fit() (use_fit=1).
    The intermediate results are cached in
    {fd}/evlpsfcl_{seeds}_x{x}_y{y}_{enc|moffat}.fits.npz and
    {fdol}/evlpsfol_{seeds}_{enc|moffat}.fits.npz, where {seeds} are the
    seeds joined by '_'.

    Parameters
    ----------
    fd : str
        The folder with the closed loop PSFs.
    seeds : list[int]
        The seeds to average.
    use_fit : int
        0: numerical method (proc_psf()). 1: model fitting (proc_psf_fit()).
    fdol : str, optional
        The folder with the open loop PSF. Defaults to fd.
    **kargs
        Passed to proc_psf() or proc_psf_fit(), e.g., EEs.

    Returns
    -------
    dict or None
        None if no closed loop PSF is found. Otherwise, with nfield
        directions sorted by x then y, and nres=1+len(EEs) columns as returned
        by proc_psf():
        'cl' : (nfield, nwvl, nres) closed loop results (arcsec)
        'avg', 'std' : (nwvl, nres) mean and standard deviation of 'cl'
            over the field
        'ol' : (nwvl, nres) open loop results (arcsec)
        'fx', 'fy', 'fr' : (nfield,) field location x, y and radius (arcsec)
        'dps' : PSF pixel size (arcsec) for each wavelength
        'wvls' : wavelengths (micron)
    """
    ress=[] #result array
    fr=[] #field point radius
    fx=[] #field point x
    fy=[] #field point y
    dps=None #PSF pixel sampling
    fns=natsorted(glob.glob(f"{fd}/evlpsfcl_{seeds[0]}_x*_y*.fits"))
    for fn in fns:
        m = re.search(r"_x([+-]?\d+(?:\.\d+)?)_y([+-]?\d+(?:\.\d+)?)\.fits$", fn)
        x, y=m.groups()
        fns2=[fn]
        for seed in seeds[1:]:
            fns2.append(f"{fd}/evlpsfcl_{seed}_x{x}_y{y}.fits")
        x, y = map(float, m.groups())
        fr.append(np.sqrt(x*x+y*y))
        fx.append(x)
        fy.append(y)
        fn_cache=f"{fd}/evlpsfcl_{'_'.join(map(str, seeds))}_x{x}_y{y}{'_moffat' if use_fit else '_enc'}.fits.npz"
        if use_fit:
            tmp=proc_psf_fit(fns2, fn_cache, **kargs)
        else:
            tmp=proc_psf(fns2, fn_cache, **kargs)
        if tmp is not None:
            res,dps,_,wvls,_=tmp
            ress.append(res)
    if len(ress)==0:
        return None
    fr=np.array(fr)
    fx=np.array(fx)
    fy=np.array(fy)

    ress=np.stack(ress)
    ind=np.lexsort((fy, fx))
    fr=fr[ind]
    fx=fx[ind]
    fy=fy[ind]
    ress=ress[ind]
    avg=np.mean(ress,axis=0) #field averaged result
    err=np.std(ress,axis=0) #variation over the field
    
    #open loop
    if fdol is None:
        fdol=fd
    fn=f"{fdol}/evlpsfol_{seeds[0]}.fits"
    fns2=[fn]
    for seed in seeds[1:]:
        fns2.append(f"{fdol}/evlpsfol_{seed}.fits")
    fn_cache=f"{fdol}/evlpsfol_{'_'.join(map(str, seeds))}{'_moffat' if use_fit else '_enc'}.fits.npz"

    if use_fit:
        ressol, dps, _, wvls, _=proc_psf_fit(fns2, fn_cache, **kargs)
    else:
        ressol, dps, _, wvls, _=proc_psf(fns2, fn_cache, **kargs)
    return {'avg':avg, 'std':err, 'cl':ress, 'ol':ressol,'fr':fr, 'fx':fx, 'fy':fy, 'dps':dps, 'wvls':wvls}
    
def concat_dict(ress):
    """
    Stack a list of dicts with the same keys (e.g., from proc_psfs() for
    several folders) into a dict of arrays with a new leading axis. None
    entries are skipped.
    """
    return {k: np.array([d[k] for d in ress if d is not None]) for k in ress[0]}
