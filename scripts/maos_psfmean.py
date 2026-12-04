#!/usr/bin/env python3
"""Read, average and crop the PSFs saved by maos.

maos saves the time averaged PSF of each seed in evlpsfcl_<seed>_x<thetax>_y<thetay>.fits
(closed loop, per evaluation direction) and evlpsfol_<seed>.fits (open loop),
with one image (HDU) per wavelength and header keywords such as WVL, DP and SUM.

- average_psf(): read PSFs from one file or average them over several files
  (e.g., seeds). PSFs of different sizes (cropped by evl.psfcrop) are padded
  to the largest one with pad_center().
- auto_crop_roi(): crop a PSF to the square that encloses a fraction of the
  energy.
- maos_psfmean(): average all the seeds found in a folder and write
  evlpsfcl_mean_x<thetax>_y<thetay>.fits and evlpsfol_mean.fits in the same
  folder, keeping the header of the first seed. Existing output files are
  overwritten.

Usage:
    maos_psfmean.py folder1 [folder2 ...]
    or in python: maos_psfmean(glob_pattern, regex) in the current directory.

Requirements: numpy, and libaos (scripts/libaos.py with aolib.so from the MAOS
build) for reading and writing PSF files.
"""
import os
import sys
import glob
import re
import numpy as np
def fft_size(n, larger=True):
    """
    Return an even integer with no prime factors other than 2, 3, 5 and 7,
    which is efficient for FFT.

    Parameters
    ----------
    n : int
        The reference size.
    larger : bool
        True: the smallest such size >= n. False: the largest such size <= n
        (n must be at least 2).

    Returns
    -------
    int
    """
    def ok(m):
        for f in (2, 3, 5, 7):
            while m % f == 0:
                m //= f
        return m == 1
    m = max(int(np.ceil(n)) if larger else int(np.floor(n)), 2)
    m += m & 1 if larger else -(m & 1)
    while not ok(m):
        m += 2 if larger else -2
    return m
def auto_crop_roi(img, fraction=0.9, total=None):
    """
    Crop the image to the smallest square, centered on the FFT center, that
    encloses `fraction` of the total energy.

    The square of even size n has its pixel (n/2, n/2) at pixel (nx/2, ny/2)
    of the image (the FFT center, where MAOS puts the PSF). n is increased to
    a size convenient for FFT (fft_size()). If the energy is not reached, or n
    does not fit in the image, n is the largest such size that fits.

    Parameters
    ----------
    img : 2-D array
        The image, indexed as img[y, x]. An aoarray from libaos read() or readbin()
        keeps its header and keywords in the output.
    fraction : float
        Fraction of the total energy to enclose, in (0, 1].
    total : float, optional
        The total energy, which includes the energy outside of the image.
        Defaults to the SUM keyword of the header of img (a MAOS PSF), or the
        sum of img if there is none.

    Returns
    -------
    sub : 2-D array
        The cropped n*n image, a C-contiguous copy of the same type and
        header as img so that it can be modified in place, e.g. by libaos
        dshift2center(). If the image is smaller than 2 pixels along either
        dimension, a copy of the whole image.
    (x0, y0) : tuple of int
        Position of sub[0, 0] in img.
    """
    ny, nx = img.shape
    if min(nx, ny) < 2:
        return img.copy(order='C'), (0, 0)
    cy, cx = ny // 2, nx // 2
    #largest even half-size-symmetric square around (cy, cx) that fits
    nmax = 2 * min(cy, cx, ny - cy, nx - cx)
    if total is None:
        total = getattr(img, 'SUM', None) #a header key (int or float)
        if not isinstance(total, (int, float)):
            total = np.sum(img)
    #integral image: cs[i, j] is the sum of img[:i, :j]
    cs = np.zeros((ny + 1, nx + 1))
    cs[1:, 1:] = np.cumsum(np.cumsum(img, axis=0), axis=1)
    h = np.arange(1, nmax // 2 + 1) #half size
    ee = cs[cy + h, cx + h] - cs[cy - h, cx + h] - cs[cy + h, cx - h] + cs[cy - h, cx - h]
    ind = np.nonzero(ee >= fraction * total)[0]
    n = 2 * h[ind[0]] if ind.size else nmax
    n = fft_size(n)
    if n > nmax:
        n = fft_size(nmax, larger=False)
    y0, x0 = cy - n // 2, cx - n // 2

    return img[y0:y0+n, x0:x0+n].copy(order='C'), (x0, y0)
def pad_center(img, n):
    """
    Pad an even sized square image with zeros to n*n, keeping the center at
    pixel (n/2, n/2), as MAOS crops PSFs (evl.psfcrop). The type and header of
    img are kept. Returns img if it is already n*n.
    """
    m = img.shape[0]
    if m == n:
        return img
    out = np.zeros_like(img, shape=(n, n)) #keeps the subclass and header
    o = n//2 - m//2
    out[o:o+m, o:o+m] = img
    return out
def average_psf(fn):
    """
    Read PSFs from one file, or average them over several files (e.g., seeds).

    PSFs of different sizes (e.g., cropped by evl.psfcrop in each seed) are
    padded to the largest size with pad_center(). Files that cannot be read,
    have an empty image, or whose number of images differs from the first
    valid file are skipped with a message.

    Parameters
    ----------
    fn : str or list[str]
        The file name(s).

    Returns
    -------
    datas : array
        One PSF per wavelength (object array of aoarray as read by
        libaos read()), each with the header of the first valid file.
    headers : list
        The header of each PSF.

    Raises
    ------
    ValueError
        If no file is valid.
    """
    from libaos import read #this uses maos libaos.so
    fns=[fn] if isinstance(fn, (str, os.PathLike)) else list(fn)
    datas=None
    count=0
    for fni in fns:
        psfs=read(os.fspath(fni))
        if psfs is None or np.size(psfs)==0:
            print(f'skip {fni}: unable to read')
            continue
        if psfs.dtype!=object: #a single image
            psfs1=np.empty(1, dtype=object)
            psfs1[0]=psfs
            psfs=psfs1
        if any(np.size(psf)==0 for psf in psfs):
            print(f'skip {fni}: has empty image')
            continue
        if datas is None:
            datas=psfs
        elif len(psfs)!=len(datas):
            print(f'skip {fni}: has {len(psfs)} images, expect {len(datas)}')
            continue
        else:
            for iwvl in range(len(datas)):
                n=max(datas[iwvl].shape[0], psfs[iwvl].shape[0])
                datas[iwvl]=pad_center(datas[iwvl], n)+pad_center(psfs[iwvl], n)
        count+=1
    if datas is None:
        raise ValueError(f'average_psf: no valid PSF file in {fns}')
    if count>1:
        datas/=count
    headers=[data.header for data in datas]
    return datas, headers
def maos_psfmean(fn1, fn2):
    """Average the PSF fits files matching fn1 over seeds with average_psf().

    Args:
        fn1: glob pattern of the input files.
        fn2: regular expression that matches the whole file name with groups
            (seed) for open loop or (seed, thetax, thetay) for closed loop.
            Files that do not match are skipped.

    Writes evlpsfol_mean.fits or evlpsfcl_mean_x<thetax>_y<thetay>.fits in
    the current directory.
    """
    from libaos import write
    r=re.compile(fn2)
    groups=dict() #files of each direction
    for fn in sorted(glob.glob(fn1)):
        m=r.fullmatch(fn)
        if m is None: #not matching the expected file name
            print('skip ' + fn)
            continue
        key=m.groups()[1:3] if len(m.groups())>=3 else ()
        groups.setdefault(key, []).append(fn)
    for key, fns in groups.items():
        print(key, len(fns), ' seeds')
        try:
            datas, _=average_psf(fns)
        except ValueError as err:
            print(err)
            continue
        if key:
            fnout='evlpsfcl_mean_x'+key[0]+'_y'+key[1]+'.fits'
        else:
            fnout='evlpsfol_mean.fits'
        if os.path.isfile(fnout):
            os.remove(fnout)
        write(datas, fnout)

if __name__ == "__main__":
    if len(sys.argv)<2:
        raise SystemExit('Usage: maos_psfmean.py folder1 [folder2 ...]')
    pwd=os.getcwd()
    for arg in sys.argv[1:]:
        os.chdir(pwd)
        os.chdir(arg)
        print(arg)
        #thetax and thetay are numbers such as 0, -17, 1.5, or 1e-05
        maos_psfmean("evlpsfcl_[0-9]*x*y*.fits", r'evlpsfcl_([0-9]+)_x([-0-9.+e]+)_y([-0-9.+e]+)\.fits')
        maos_psfmean("evlpsfol_[0-9]*.fits", r'evlpsfol_([0-9]+)\.fits')
