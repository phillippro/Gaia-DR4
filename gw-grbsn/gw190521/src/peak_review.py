"""Independent variants of the r-band image fit for reviewer inspection.

Refit all 63 stamps at their original weights. Vary noise weights, position
estimation or the calibrator set, one at a time. Fits share the images and
selection. They measure sensitivity, not independent detections.
"""
from pathlib import Path
import io
import csv
import warnings
import zipfile
import numpy as np
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

import raw_ztf as z
from phot import rows, ROOT, RES, DATA, U

OUT = ROOT / 'checks'
MODES = ['original', 'sky', 'model', 'centroid'] + ['omit_' + s for s in z.CAL]


def fit(stamp, dx, dy, shape, noise, gain, mode):
    """Profile out the flux and the sloping background at a given location."""
    data = stamp[z.MASK]
    sky = np.median(stamp[(z.R2 > 25) & z.MASK])
    var = noise**2 + np.maximum(data - sky, 0.) / gain
    if mode == 'sky':
        var[:] = noise**2

    def profile(offset):
        psf = z.moffat(z.XX - dx - offset[0], z.YY - dy - offset[1], *shape)
        design = np.column_stack([psf[z.MASK], z.MAT])
        root = np.sqrt(var)
        # Use SVD, independent of the production code's normal equations.
        co = np.linalg.lstsq(design / root[:, None], data / root, rcond=None)[0]
        return co, (data - design @ co) / root, psf

    offset = np.zeros(2)
    if mode == 'centroid':
        sol = least_squares(lambda d: profile(d)[1], offset, bounds=(-1., 1.))
        if not sol.success:
            raise RuntimeError(sol.message)
        offset = sol.x
    if mode == 'model':
        for _ in range(5):
            co, _, psf = profile(offset)
            var = noise**2 + np.maximum(co[0] * psf[z.MASK], 0.) / gain
    co, err, _ = profile(offset)
    img = stamp - (co[1] + co[2]*z.XX/7. + co[3]*z.YY/7.)
    norm = np.full_like(stamp, np.nan)
    norm[z.MASK] = err
    return dict(adu=co[0], image=img, residual=norm, dx=offset[0], dy=offset[1],
                chi=err@err/(len(err)-(6 if mode == 'centroid' else 4)))


def frame(row, weight, content):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', FITSFixedWarning)
        im, header = fits.getdata(io.BytesIO(content), header=True)
        im = im.astype(float)
        xy = WCS(header).all_world2pix(z.POS, 0)
    gain = float(header['GAIN'])
    noise = z.mad(im[::2, ::2])
    clr = float(header.get('CLRCOEFF', 0))
    good = {}
    for i, (x, y) in enumerate(xy[2:]):
        try:
            good[i] = z.fitstar(im, x, y, float(row['seeing']), noise, gain,
                                header.get('SATURATE', 48000))
        except (ValueError, np.linalg.LinAlgError, FloatingPointError):
            continue
    assert len(good) == int(row['nstar']) >= 2
    expected = []
    for sid in (z.CHECK,)+z.CAL:
        r = float(z.STARS[sid]['rMeanPSFMag'])
        gr = float(z.STARS[sid]['gMeanPSFMag']) - r
        expected.append(z.fl(r - clr*gr) * U)
    output = []
    maps = []
    for mode in MODES:
        used = [i for i in good if mode != 'omit_' + z.CAL[i]]
        assert used
        params = np.median([good[i] for i in used], axis=0)
        def extract(j):
            i0, j0, c, d = z.pos(*(xy[j]+params[:2]))
            return fit(z.slice15(im, i0, j0), c, d, params[4:], noise, gain, mode)
        ratio = np.array([expected[i+1]/extract(i+2)['adu'] for i in used])
        # A median zero point in magnitudes is a log-median scale factor.
        scale = np.exp(np.median(np.log(ratio)))
        rec = dict(id=row['id'], day=float(row['t']), field=row['field'], mode=mode,
                   n_cal=len(used), calibrators='|'.join(z.CAL[i] for i in used),
                   wt=weight, scale=scale, expected_ujy=expected[0])
        for j, key in enumerate(('target', 'check')):
            a = extract(j)
            rec[key+'_ujy'] = scale*a['adu']
            rec[key+'_dx'] = a['dx']
            rec[key+'_dy'] = a['dy']
            rec[key+'_chi'] = a['chi']
            if mode == 'original':
                assert abs(rec[key+'_ujy']-U*float(row[key+'_flux'])) < 1e-6
                assert abs(a['chi']-float(row[key+'_chi'])) < 1e-6
                maps.extend([a['image']*scale, a['residual']])
        output.append(rec)
    return output, maps


def summarize(frames):
    by_mode = []
    for mode in MODES:
        group = [r for r in frames if r['mode'] == mode]
        assert len(group) == 63
        for nmin in ((1,2) if mode.startswith('omit_') else (1,)):
            a = [r for r in group if r['n_cal'] >= nmin]
            w = np.array([r['wt'] for r in a])
            # For the optional two-calibrator minimum, re-balance the reference
            # weights to the peak share in each field after dropping exposures.
            field = np.array([r['field'] for r in a])
            w /= w[w>0].sum()
            for name in np.unique(field):
                mask = field == name
                ref = mask & (w < 0)
                w[ref] *= -w[mask & (w > 0)].sum()/w[ref].sum()
            assert (w>0).sum()==4 and abs(w.sum()) < 1e-12
            t, c, e = np.array([[r[k] for r in a] for k in ('target_ujy','check_ujy','expected_ujy')])
            delta = w @ t
            star = w @ (c-e)
            dx, dy = np.array([[r[k] for r in a] for k in ('target_dx','target_dy')])
            by_mode.append(dict(mode=mode, min_required=nmin, min_used=min(r['n_cal'] for r in a),
                   n_ref=int(np.sum(w<0)), n_peak=int(np.sum(w>0)), delta_ujy=delta,
                   check_delta_ujy=star, subtract_check_ujy=delta-star,
                   max_shift_px=np.hypot(dx,dy).max()))
    return by_mode


def save(name, records):
    with (OUT/name).open('w', newline='') as fp:
        w = csv.DictWriter(fp, list(records[0]), lineterminator='\n')
        w.writeheader()
        for row in records:
            w.writerow({key:format(x,'.12g') if isinstance(x,(float,np.floating)) else x
                        for key,x in row.items()})


def run():
    catalog = {r['id']:r for r in rows('reduction_forced.csv')}
    weights = {r['id']:float(r['weight']) for r in rows('weights.csv', RES) if r['band']=='r'}
    results = []
    images = []
    with zipfile.ZipFile(DATA/'images_r.zip') as zf:
        for name in sorted(zf.namelist()):
            key = Path(name).stem
            out, maps = frame(catalog[key], weights[key], zf.read(name))
            results.extend(out)
            if weights[key]>0:
                images.append((out[0], maps))
    assert len(results) == 63*len(MODES) and len(images) == 4
    summary = summarize(results)
    assert abs(summary[0]['delta_ujy']-float(rows('contrasts.csv', RES)[0]['delta'])) < 1e-6
    assert abs(summary[0]['check_delta_ujy']-6.66265717708)<1e-5
    save('peak_frames.csv', results)
    save('peak_variants.csv', summary)
    for a in summary:
        print(a['mode'], a['n_ref'], round(a['delta_ujy'], 4),
              round(a['check_delta_ujy'],4), round(a['subtract_check_ujy'],4), flush=True)
    return images


def render(images):
    """Internal visual check using native detector pixels, with no registration or interpolation."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator
    from matplotlib.colors import SymLogNorm
    from matplotlib.lines import Line2D

    ink, blue, faded = '#172e40', '#006793', '#496173'
    plt.rcParams.update({'font.family':'DejaVu Sans', 'text.color':ink, 'font.size':10,
                         'axes.labelcolor':ink, 'xtick.color':ink, 'ytick.color':ink})
    fig = plt.figure(figsize=(10., 11.2), facecolor='white')
    fig.text(.043, .949, 'J1249+3449   /   ZTF  r     •     IMAGE REVIEW', fontsize=10,
             weight='bold', color=blue)
    fig.text(.043, .903, 'The four exposures near maximum', fontsize=23, weight='bold')
    fig.text(.043, .872,
             'Each row compares the quasar with the reserved star in the same 30 s exposure.',
             color=faded, fontsize=11)
    lefts = [.199, .385, .606, .792]
    width, height = .166, .166 / 1.12
    for x, label in zip(lefts, ['Quasar', 'Fit residual', 'Reserved star', 'Fit residual']):
        fig.text(x+width/2., .827, label, ha='center', weight='bold', fontsize=10.5,
                 color=ink if 'residual' not in label else faded)
    maps = []
    for i, (row, group) in enumerate(images):
        y = .660 - .165*i
        fig.text(.043, y+.108, 'Day %+.2f' % row['day'], weight='bold', fontsize=11.5)
        fig.text(.043, y+.080, 'Field '+row['field'], color=faded)
        fig.text(.043, y+.058, row['id'][:4]+'-'+row['id'][4:6]+'-'+row['id'][6:8],
                 color=faded, fontsize=9.5)
        fig.text(.043, y+.021, '%.1f μJy' % row['target_ujy'], fontsize=10.5, color=blue,
                 weight='bold')
        for j, (x, pixels) in enumerate(zip(lefts, group)):
            ax = fig.add_axes([x, y, width, height])
            ax.set_axis_off()
            if j % 2 == 0:
                panel = ax.imshow(pixels, origin='lower', cmap='cividis',
                                  norm=SymLogNorm(linthresh=2., vmin=-2., vmax=40., base=10.),
                                  interpolation='nearest')
            else:
                panel = ax.imshow(pixels, origin='lower', cmap='RdBu_r', vmin=-4., vmax=4.,
                                  interpolation='nearest')
                for spine in ax.spines.values():
                    spine.set_visible(False)
                ax.add_artist(plt.Circle((7, 7), 7.42, edgecolor='#aebec7', fill=False, lw=.6))
            maps.append(panel)
    for j, label in enumerate(['Sky-subtracted flux  (μJy per pixel)', 'Residual  (pixel noise units)']):
        x = [.199, .606][j]
        ax = fig.add_axes([x, .116, .352, .012])
        cb = fig.colorbar(maps[j], cax=ax, orientation='horizontal', extend='both')
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=8, width=.5, length=2.2)
        cb.ax.xaxis.set_minor_locator(FixedLocator([]))
        vals = [[-2, 0, 2, 5, 10, 20, 40], [-4,-2,0,2,4]][j]
        cb.set_ticks(vals)
        cb.set_ticklabels(list(map(str,vals)))
        fig.text(x+.176,.137,label,ha='center',fontsize=9,weight='bold')
    fig.add_artist(Line2D([.043,.958],[.073,.073],color='#c8d6df',lw=.75))
    fig.text(.043,.048,'Native 15 × 15 pixel stamps in detector coordinates. The left labels give the quasar flux from its PSF fit.',
             color=faded,fontsize=9.3)
    fig.text(.043,.027,'The flux scale is linear near zero and logarithmic above 2 μJy. Residuals use the fitted pixels inside radius 7.',
             color=faded,fontsize=9.3)
    fig.savefig(OUT/'peak_stamps.png', dpi=165)
    plt.close(fig)


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    render(run())
