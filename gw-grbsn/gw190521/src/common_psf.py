"""Cross-convolve peak and reference r images with observed field stars.

This is a sensitivity test using the original sample and temporal weights.
No analytic PSF, estimated quasar centroid, fitted stellar shape, fitted
astrometric shift or image zero point enters the cross-convolutions.
See Gal-Yam et al. 2004, doi:10.1086/422841, Section 2.2, footnote 2.
"""
import csv
import io
from pathlib import Path
import warnings
import zipfile

from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np
from scipy.signal import fftconvolve

import raw_ztf as z
from phot import DATA, ROOT, RES, U, rows

# The two PSF stars present in the accepted set on every one of the 63 frames.
ANCHORS = (z.CAL[1], z.CAL[3])
WIDTHS = (1.1, 1.6, 2.4)
OUT = ROOT / 'checks'
YY, XX = np.mgrid[-7:8, -7:8]
VV, UU = np.mgrid[-14:15, -14:15]


def blank_sky():
    """Fixed grid in sky coordinates. No cut on the measured blank flux."""
    cat = np.array([(float(r['raMean']), float(r['decMean'])) for r in z.STARS.values()])
    center = np.array([z.RA, z.DEC])
    factor = np.array([3600.*np.cos(np.deg2rad(z.DEC)), 3600.])
    coords = []
    for dy in range(-90, 91, 18):
        for dx in range(-90, 91, 18):
            pos = center + [dx, dy]/factor
            dist = np.linalg.norm((cat-pos)*factor, axis=1)
            if dist.min() >= 12. and dx*dx+dy*dy >= 12**2:
                coords.append(pos)
    return np.array(coords)


def stamps(image, xy):
    """Native samples, background from an outer annulus, cosine taper at edge."""
    ix, iy = np.floor(xy+.5).astype(int).T
    if not (np.all((ix>=7) & (ix<image.shape[1]-7)) and
            np.all((iy>=7) & (iy<image.shape[0]-7))):
        raise ValueError('A required position falls outside a cutout')
    pix = image[iy[:,None,None]+YY, ix[:,None,None]+XX].astype(float)
    offset = xy - np.stack((ix, iy), axis=-1)
    dx = XX-offset[:,0,None,None]
    dy = YY-offset[:,1,None,None]
    rr = np.hypot(dx, dy)
    # Project out a plane on the original pixel centers without resampling.
    ann = (rr>=5.5) & (rr<=7.)
    mat = np.stack([np.ones_like(dx), dx, dy], axis=-1)
    A = np.einsum('nyxj,nyxk,nyx->njk', mat, mat, ann)
    v = np.einsum('nyxj,nyx,nyx->nj', mat, pix, ann)
    beta = np.linalg.solve(A, v[..., None])[...,0]
    bg = np.einsum('nyxj,nj->nyx', mat, beta)
    window = .5+.5*np.cos(np.pi*np.clip((rr-5.)/1.5, 0., 1.))
    return (pix-bg)*window, offset


def expected(sid, clr):
    r = z.STARS[sid]
    mag = float(r['rMeanPSFMag'])
    color = float(r['gMeanPSFMag'])-mag
    return float(U*z.fl(mag-clr*color))


def read_images():
    blanks = blank_sky()
    coords = np.vstack([np.array(z.POS)[[0, 1, 3, 5]], blanks])
    weights = {r['id']:float(r['weight']) for r in rows('weights.csv', RES) if r['band']=='r'}
    frames = {}
    with zipfile.ZipFile(DATA/'images_r.zip') as archive:
        for name in sorted(archive.namelist()):
            key = Path(name).stem
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', FITSFixedWarning)
                im, header = fits.getdata(io.BytesIO(archive.read(name)), header=True)
                sky = WCS(header)
                xy = sky.all_world2pix(coords, 0)
            clr = float(header['CLRCOEFF'])
            data, offsets = stamps(im, xy)
            for j,sid in enumerate(ANCHORS):
                data[2+j] /= expected(sid, clr)
            frames[key] = dict(w=weights[key], field=int(header['FIELDID']), data=data,
                               offset=offsets, expected=expected(z.CHECK,clr),
                               matrix=sky.pixel_scale_matrix*3600.)
    assert len(frames)==63 and frames.keys()==weights.keys()
    valid = np.logical_and.reduce([np.isfinite(f['data']).all(axis=(1,2)) for f in frames.values()])
    assert valid[:4].all()
    for f in frames.values():
        f['data'] = f['data'][valid]
        f['offset'] = f['offset'][valid]
    return frames, blanks[valid[4:]]


def convolve(a,b):
    """Linear convolution of corresponding stamps with no padded data reuse."""
    return fftconvolve(a,b,mode='full', axes=(-2,-1))


def project(images, offsets, scale):
    """Evaluate the same Gaussian-weighted sum at the sum of the two centers."""
    r2 = (UU-offsets[:,0,None,None])**2 + (VV-offsets[:,1,None,None])**2
    return (images*np.exp(-.5*r2/scale**2)).sum(axis=(1,2))


def difference(peak, ref, star, widths=WIDTHS):
    # This is bilinear, so sky background and noise of the star kernel
    # enter the numerator and denominator together. Use it as a check.
    ix = np.r_[0,1,4:len(peak['data'])]
    t, r = peak['data'][ix], ref['data'][ix]
    cp = peak['data'][star:star+1]
    cr = ref['data'][star:star+1]
    p, q = peak['offset'], ref['offset']
    term_p = convolve(t, cr)
    term_r = convolve(r, cp)
    profile = convolve(cp, cr)
    results = []
    for width in widths:
        denom = project(profile,p[star:star+1]+q[star:star+1],width)[0]
        assert denom>0.
        high = project(term_p,p[ix]+q[star],width)
        low = project(term_r,q[ix]+p[star],width)
        values = (high-low)/denom
        values[1] -= peak['expected']-ref['expected']
        results.append(values)
    return np.array(results)


def calc(frames):
    # The marginal weights over all same-field pairs recover the signed
    # temporal weights. Reuse of frames does not increase the sample size.
    outputs = []
    table = []
    for peak_id,peak in frames.items():
        if peak['w']<=0:
            continue
        refs = [(k,v) for k,v in frames.items() if v['w']<0 and v['field']==peak['field']]
        norm = -sum(v['w'] for k,v in refs)
        for ref_id,ref in refs:
            wt = -peak['w']*ref['w']/norm
            # Within a field the local linear sky transformation is nearly
            # unchanged. Keep this diagnostic in arcseconds per pixel.
            delta = np.linalg.norm(peak['matrix']-ref['matrix'],ord=2)
            d = np.stack([difference(peak, ref, k) for k in (2,3)])
            outputs.append(wt*d)
            for j, sid in enumerate(ANCHORS):
                for l, width in enumerate(WIDTHS):
                    table.append(dict(peak=peak_id, reference=ref_id, field=peak['field'],
                                      anchor=sid, width=width, weight=wt,
                                      target_ujy=d[j,l,0], check_ujy=d[j,l,1],
                                      wcs_difference=delta))
    return np.sum(outputs, axis=0), table


def synthetic(frame, donor, sigmas):
    """Transfer a separate real PSF to the target phase and add a static host.

    The donor is already sky-subtracted and tapered. The deposited profile
    undergoes the target's sky projection and taper. The absolute gain of the
    template is fixed by its catalog magnitude. These are noiseless additions
    with noisy empirical kernels, not independent simulated observations.
    """
    from scipy.ndimage import fourier_shift, gaussian_filter
    offsets = frame['offset']
    pos = offsets[0]
    donor_stamp = np.pad(frame['data'][donor], 12)
    shift = (pos-offsets[donor])[::-1]
    core = np.fft.ifftn(fourier_shift(np.fft.fftn(donor_stamp), shift)).real
    kernel = []
    for sigma in sigmas:
        t = core if sigma == 0. else gaussian_filter(core, sigma, mode='constant')
        st, _ = stamps(t, np.array([pos+19.]))
        kernel.append(st[0])
    # Position 0 is the original point template outside the step, position
    # 1 is unused and reserved for the function's normal check-star slot.
    # Indices 2 and 3 remain the empirical calibration stars.
    step = kernel[0] * float(frame['w']>0)
    trial = np.stack([kernel[0], kernel[0], *frame['data'][2:4], step, *kernel[1:]])
    offset = np.array([pos, pos, *offsets[2:4], pos, *([pos]*(len(kernel)-1))])
    return dict(frame, data=trial, offset=offset, expected=0.)


def injection(frames):
    """Keep the two calibration and injection directions separate."""
    sigmas = [0., 1.5, 3.]
    result = []
    for k, name in enumerate(ANCHORS):
        idx, donor = 2+k, 3-k
        templates = {key: synthetic(frame, donor, sigmas) for key,frame in frames.items()}
        responses = []
        for p in templates.values():
            if p['w']<=0:
                continue
            refs = [d for d in templates.values() if d['field']==p['field'] and d['w']<0]
            norm = sum(r['w'] for r in refs)
            for r in refs:
                responses.append((p['w']*r['w']/norm)*difference(p,r,idx))
        values = np.sum(responses, axis=0)
        for w, v in zip(WIDTHS, values):
            # A 100 microJy constant component, with 0, 50 or 100 percent
            # of that flux extended. Add three levels of point-source change.
            for sigma, host in [(0.,0.), (1.5,50.), (1.5,100.), (3.,50.), (3.,100.)]:
                column = 0 if sigma==0 else 2+sigmas.index(sigma)
                constant = (100.-host)*v[0]+host*v[column]
                for step in (0., 5.54, 37.87):
                    recovered = constant + step*v[2]
                    result.append(dict(anchor=name,donor=ANCHORS[1-k],width=w,
                        host_sigma_px=sigma,host_ujy=host,constant_point_ujy=100.-host,
                        added_ujy=step,constant_bias_ujy=constant,point_response=v[2],
                        recovered_ujy=recovered,residual_ujy=recovered-step))
    return result


def write(name, values):
    with (OUT/name).open('w',newline='') as fp:
        output = csv.DictWriter(fp,list(values[0]),lineterminator='\n')
        output.writeheader()
        for row in values:
            output.writerow({key:format(v,'.12g') if isinstance(v,(float,np.floating)) else v
                             for key,v in row.items()})


def run():
    frames, coords = read_images()
    result, pairs = calc(frames)
    assert len(coords)>=20
    summary, locations = [], []
    for k, name in enumerate((*ANCHORS, 'mean')):
        data = result[k] if k<2 else result.mean(axis=0)
        for j, width in enumerate(WIDTHS):
            f = data[j]
            blank = f[2:]
            med = np.median(blank)
            summary.append(dict(anchor=name,width=width,n_pair=len(pairs)//(len(WIDTHS)*2),
                                target_ujy=f[0],check_ujy=f[1],corrected_ujy=f[0]-f[1],
                                n_blank=len(blank),blank_median_ujy=med,blank_mad_ujy=z.mad(blank),
                                blank_min_ujy=blank.min(),blank_max_ujy=blank.max()))
            for (ra,dec),flux in zip(coords,blank):
                locations.append(dict(anchor=name,width=width,ra=ra,dec=dec,delta_ujy=flux))
            print(name,width,'QSO %.3f check %.3f residual %.3f blanks %d %.3f %.3f'%(f[0],f[1],f[0]-f[1],
                  len(blank),med,z.mad(blank)),flush=True)
    print('pairs',summary[0]['n_pair'],'max linear WCS change',max(p['wcs_difference'] for p in pairs))
    write('common_psf.csv',summary)
    write('common_psf_pairs.csv',pairs)
    write('common_psf_sky.csv',locations)
    additions = injection(frames)
    write('common_psf_injections.csv', additions)
    main = [x for x in additions if x['width']==1.6]
    for key in ['constant_bias_ujy','point_response','residual_ujy']:
        print(key,min(x[key] for x in main),max(x[key] for x in main))
    return summary


if __name__=='__main__':
    run()
