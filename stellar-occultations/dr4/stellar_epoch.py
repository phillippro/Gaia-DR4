"""Gaia DR4 DataLink 3-product audit and conditional occultation sensitivity.

Python 3.10+, requests, astropy, numpy, pandas. Supply stellar identifiers,
never SSO identifiers. Input CSV: star,t0[,tc,duration,f] (day, s, s, ratio).
A real template needs an independently predicted tc and positive duration.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import io
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
import requests
from astropy.io import fits

URL = 'https://gea.esac.esa.int/data-server/data'
PRODUCTS = ('EPOCH_ASTROMETRY', 'EPOCH_PHOTOMETRY_CCD', 'EPOCH_IMAGE')
EXP = 4494 * 0.0009828
DAY = 86400.
NAN = np.nan


def download(job):
    prod, ids, dest = job
    missing = [str(s) for s in ids if not (dest / f'{s}_{prod}.fits').exists()]
    if not missing:
        return
    params = dict(VALID_DATA='false', ID=','.join(missing), RELEASE='Gaia DR4',
                  DATA_STRUCTURE='DATAMODEL_GAIA', FORMAT='fits',
                  RETRIEVAL_TYPE=prod, USE_ZIP_ALWAYS='true')
    r = requests.get(URL, params=params, timeout=(25, 300))
    r.raise_for_status()
    with zipfile.ZipFile(io.BytesIO(r.content)) as archive:
        for fn in archive.namelist():
            if not fn.lower().endswith('.fits'):
                continue
            data = archive.read(fn)
            with fits.open(io.BytesIO(data)) as hd:
                table = hd[1].data
                if not len(table):
                    continue
                present = {str(int(s)) for s in np.unique(table['source_id'])}
                if not present <= set(missing):
                    raise ValueError('Unexpected source in DataLink response')
                if prod not in fn.upper():
                    raise ValueError('Unexpected product')
                for sid in sorted(present):
                    out = dest / f'{sid}_{prod}.fits'
                    part = out.with_suffix('.part')
                    if len(present) == 1:
                        part.write_bytes(data)
                    else:
                        # DR4 combines IDs into one FITS for a multi-source GET.
                        mask = table['source_id'] == int(sid)
                        columns = [fits.Column(name=c.name,format=c.format,
                                              unit=c.unit,array=table[c.name][mask])
                                   for c in hd[1].columns]
                        fits.BinTableHDU.from_columns(columns).writeto(part,overwrite=True)
                    part.replace(out)


def fetch(ids, dest):
    dest.mkdir(exist_ok=True, parents=True)
    for k in range(0, len(ids), 4):
        with ThreadPoolExecutor(3) as pool:
            jobs = [pool.submit(download, (p, ids[k:k+4], dest)) for p in PRODUCTS]
            for prod, job in zip(PRODUCTS, jobs):
                try:
                    job.result()
                except (requests.RequestException, OSError, zipfile.BadZipFile, ValueError) as e:
                    print(prod, str(e), flush=True)


def read_product(fn, sid):
    if not fn.exists():
        return {}
    with fits.open(fn, memmap=False) as hd:
        tab = hd[1].data
        # Access variable length columns before closing or slicing the FITS heap.
        cols = {key.lower(): tab[key] for key in tab.names}
        if not np.all(cols['source_id'] == sid):
            raise ValueError('Source mismatch')
        rows = {int(tid): {k: v[j] for k, v in cols.items()}
                for j, tid in enumerate(cols['transit_id'])}
        if len(rows) != len(tab):
            raise ValueError('Duplicate source/transit')
    return rows


def value(row, key, k, default=NAN):
    arr = row.get(key, ())
    return float(arr[k]) if len(arr) > k else default


def apertures(row):
    """Approximate background-subtracted rates for complete ungated AF windows."""
    if not row:
        return {}
    last = 8 if row['ccd_row'] == 4 else 9
    al = np.asarray(row['n_samp_al'][1:last+1], dtype=int)
    ac = np.asarray(row['n_samp_ac'][1:last+1], dtype=int)
    samples = row['af19_samples']
    if np.any(al < 1) or np.any(ac < 1) or int(al @ ac) != len(samples):
        return {}
    counts, start = {}, 0
    for j, (n, m) in enumerate(zip(al, ac), 1):
        charge = np.array(samples[start:start+n*m], float).reshape((n, m))
        start += n*m
        if row['gates'][j] or (int(row['ccd_acq_flags'][j]) & 0x80):
            continue
        if j > 1 and m == 1 and (len(row['shape_af']) != n or np.any(row['shape_af'] != 11)):
            continue
        # One-dimensional samples sum 12 AC pixels; bright-star AF1 bins 2.
        pixel_count = n*m * (12 if m == 1 else 2 if j == 1 else 1)
        counts[j] = np.sum(charge)/EXP - pixel_count*float(row['background'][j])
    return counts


def extract(sid, dest):
    a, p, im = [read_product(dest / f'{sid}_{prod}.fits', sid) for prod in PRODUCTS]
    joint = set(a) & set(p) & set(im)
    stats = dict(star=sid, ast=len(a), phot=len(p), image=len(im), joint=len(joint))
    rows = []
    for tid, ar in a.items():
        pr, ir = p.get(tid, {}), im.get(tid, {})
        counts = apertures(ir)
        for j in range(1, 10):
            sec = value(ar,'obs_time_tcb',j)*1e-9
            if not 0 < sec < 6e8:
                sec = NAN
            check = value(pr,'af_obs_time',j-1)*DAY - sec - float(ar['obs_time_bary_corr'])*1e-9
            g = int(value(ar,'gates',j,-1))
            flag = int(value(pr,'phot_ccd_proc_flags',j,-1))
            ipd = int(value(ar,'ccd_proc_flags',j,-1))
            rate = value(pr,'af_flux',j-1)
            err = value(pr,'af_flux_error',j-1)
            w = value(ar,'centroid_pos_al',j)
            we = value(ar,'centroid_pos_error_al',j)
            img = counts.get(j,NAN)
            # Keep PhotPipe source-accumulation outliers (bit 7) in the search.
            valid = (abs(check) < .03 and g == 0 and (flag & 0x12B) == 0 and
                     (ipd & 15) == 0 and np.isfinite([rate, err, w, we, img]).all()
                     and err > 0 and we > 0)
            rows.append(dict(star=sid, transit=tid, af=j, tcb_s=sec, dt_s=check,
                             g_class=int(ar['g_class']), gate=g, flag=flag, ipd=ipd,
                             blended=bool(ar['blended']), multi=bool(ar['multipeak']),
                             scan_deg=value(ar,'scan_pos_angle',j), flux=rate,
                             flux_err=err, al_mas=w, al_err=we, image_rate=img,
                             valid=valid, joint=tid in joint))
    return pd.DataFrame(rows), stats


def baseline(tab):
    """Leave out the full target transit for each per-CCD, per-class baseline."""
    tab = tab.copy().reset_index(drop=True)
    for c in ('base','sigma','im_base','im_sigma'):
        tab[c] = NAN
    groups = tab[tab.valid].groupby(['star','af','g_class'])
    for _, x in groups:
        if len(x) < 6:
            continue
        for col, b, s in [('flux','base','sigma'),('image_rate','im_base','im_sigma')]:
            v = x[col].to_numpy()
            m = np.tile(v, (len(v), 1))
            np.fill_diagonal(m,NAN)
            mu = np.nanmedian(m,axis=1)
            mad = 1.4826*np.nanmedian(abs(m - mu[:,None]),axis=1)
            sigma = np.maximum(mad, 0.01*mu)
            if col=='flux':
                sigma = np.maximum(sigma,x.flux_err.to_numpy())
            tab.loc[x.index,b] = mu
            tab.loc[x.index,s] = sigma
    tab['usable'] = tab.valid & (tab.base>0) & (tab.im_base>0)
    return tab


def matrix(tab):
    tab = tab.sort_values(['star','transit','af'])
    if len(tab) % 9 or not np.array_equal(tab.af.to_numpy(),np.tile(np.arange(1,10),len(tab)//9)):
        raise ValueError('Must retain every AF slot including missing values')
    d = {k:tab[k].to_numpy().reshape(-1,9) for k in
         ['star','transit','tcb_s','flux','base','sigma','im_base','im_sigma',
          'image_rate','usable','al_mas','al_err','blended','multi']}
    take = d['usable'].sum(1)>=6
    return {k:v[take] for k,v in d.items()}


def score(d, idx, center, duration, ratio, inject):
    t = d['tcb_s'][idx] - np.asarray(center)[:,None]
    span = np.broadcast_to(duration,len(idx))[:,None]
    overlap = np.minimum(t + EXP/2,span/2) - np.maximum(t - EXP/2,-span/2)
    q = np.maximum(0.,overlap/EXP)
    valid = d['usable'][idx] & (q>0)
    # Positive foreground flux changes baseline and fractional dilution.
    # q=1 completely masks the stellar component only. Errors are held fixed.
    def triggers(signal,baseline,sigma):
        mu = d[baseline][idx]
        loss = 1 - d[signal][idx]/mu + (q if inject else 0)
        frac = loss/(1 + np.broadcast_to(ratio,len(idx))[:,None])
        snr = loss * mu/d[sigma][idx]
        return valid & (frac>=.10) & (snr>=5), valid & (frac>=.10) & (snr>=3)
    one, two = triggers('flux','base','sigma')
    one_i, two_i = triggers('image_rate','im_base','im_sigma')
    def adjacent(x):
        return (x[:,1:] & x[:,:-1]).any(axis=1)
    return dict(single=one.any(axis=1), pair=adjacent(two),
                single_image=(one&one_i).any(axis=1), pair_image=adjacent(two&two_i))


def calibrate(d, dest, count, seed):
    if not len(d['star']):
        return
    rng = np.random.default_rng(seed)
    lo = np.nanmin(d['tcb_s'],axis=1)-EXP/2
    hi = np.nanmax(d['tcb_s'],axis=1)+EXP/2
    result, controls = [], []
    for dur in [.5,1.,3.,5.,10.]:
        # One unmodified control per distinct transit at a displaced prediction.
        # No orbit is assigned to unrelated control stars.
        index = np.arange(len(lo))
        pseudo_t = (lo+hi)/2 + rng.choice([-1,1],len(lo))*12.
        null = score(d,index,pseudo_t,dur,0,False)
        controls.append(pd.DataFrame(dict(star=d['star'][:,0], transit=d['transit'][:,0],
                                          duration=dur, displaced_tcb_s=pseudo_t, **null)))
        idx = rng.integers(0,len(lo),count)
        tc = rng.uniform(lo[idx],hi[idx])
        for f in [0.,1.,3.]:
            rec = score(d,idx,tc,dur,f,True)
            raw = score(d,idx,tc,dur,f,False)
            row = dict(duration=dur, ratio=f, trials=count)
            for k in rec:
                row[k] = int(rec[k].sum())
                row[k+'_new'] = int((rec[k]&~raw[k]).sum())
            result.append(row)
    pd.DataFrame(result).to_csv(dest/'recovery.csv',index=False)
    pd.concat(controls).to_csv(dest/'controls.csv',index=False)


def match(targets, tab, d, dest):
    lookup = {(int(s),int(t)):j for j,(s,t) in enumerate(zip(d['star'][:,0],d['transit'][:,0]))}
    out = []
    for k, target in enumerate(targets.to_dict('records')):
        sid, t0 = int(target['star']), float(target['t0'])*DAY
        group = tab[tab.star==sid]
        nearby = group.loc[abs(group.tcb_s-t0)<=60,'transit'].unique()
        result = dict(index=k,star=sid,t0=target['t0'],n_near=len(nearby))
        if group.empty:
            result.update(status='no_astrometry')
        elif len(nearby)!=1:
            result.update(status='missing_or_ambiguous')
        else:
            tid = int(nearby[0])
            sub = group[group.transit==tid]
            result.update(transit=str(tid), n_valid=int(sub.usable.sum()), joint=bool(sub.joint.any()),
                          blended=bool(sub.blended.any()), multipeak=bool(sub.multi.any()))
            if (sid,tid) not in lookup:
                result.update(status='unusable')
            elif not (np.isfinite(target.get('tc',NAN)) and target.get('duration',0)>0):
                result.update(status='needs_prediction')
            else:
                j = lookup[sid,tid]
                duration = float(target['duration'])
                center = t0+float(target['tc'])
                for shift in [0.,-12.,12.]:
                    r = result.copy()
                    r.update(shift_s=shift, duration=duration,status='window')
                    te = center+shift
                    use = d['usable'][j]
                    dx = d['tcb_s'][j]-te
                    on = use & (abs(dx)<(duration+EXP)/2)
                    off = use & ~on
                    r['overlap_ccd'] = int(on.sum())
                    if not on.any():
                        r.update(status='no_overlap')
                    else:
                        # Test loss relative to stellar baseline only, with
                        # no subtraction of uncalibrated asteroid light.
                        for key,val in score(d,[j],[te],duration,0,False).items():
                            r[key] = bool(val[0])
                        if off.sum()>=3:
                            w = d['al_mas'][j]
                            fit = np.polyfit(dx[off],w[off],1,w=1/d['al_err'][j,off])
                            r['max_abs_al_resid_mas'] = np.max(abs(w[on]-np.polyval(fit,dx[on])))
                    out.append(r)
                continue
        out.append(result)
    pd.DataFrame(out).to_csv(dest/'matches.csv',index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--ids',nargs='+',type=int,default=[])
    ap.add_argument('--targets',type=Path)
    ap.add_argument('--trials',type=int,default=10000,help='per duration and flux ratio')
    ap.add_argument('--seed',type=int,default=20261222)
    ap.add_argument('--offline',action='store_true')
    opt = ap.parse_args()
    dest = opt.out
    dest.mkdir(parents=True,exist_ok=True)
    targets = pd.read_csv(opt.targets,dtype={'star':'int64'}) if opt.targets else None
    ids = sorted(set(opt.ids + ([] if targets is None else targets.star.tolist())))
    if not ids:
        ap.error('provide --ids or --targets')
    if not opt.offline:
        fetch(ids,dest)
    tabs, audit = [], []
    for sid in ids:
        tab, row = extract(sid,dest)
        print(row,flush=True)
        audit.append(row)
        if len(tab):
            tabs.append(tab)
    pd.DataFrame(audit).to_csv(dest/'audit.csv',index=False)
    if not tabs:
        raise SystemExit('No astrometry; no counts or rates for missing data.')
    tab = baseline(pd.concat(tabs))
    tab.to_csv(dest/'stellar_ccd.csv',index=False)
    d = matrix(tab)
    if targets is not None:
        match(targets,tab,d,dest)
    print('usable transits',len(d['star']),flush=True)
    if opt.trials:
        calibrate(d,dest,opt.trials,opt.seed)


if __name__=='__main__':
    main()
