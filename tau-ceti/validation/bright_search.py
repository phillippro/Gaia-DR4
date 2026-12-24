"""Repeat the target searches with the external stellar calibration held fixed."""
import numpy as np
import pandas as pd
from data import YEAR, orbit, solve
from recovery import AMPS, DRAWS, GRID, MATCH, NULLS, SEED, Search, amplitude, circular, reduce_many
from observations import save


def calibrated_search(s, predictions, periods, out, n=DRAWS, nulls=NULLS):
    scan = Search(s, False)
    groups = np.broadcast_to(s.groups[:,None], s.mask.shape)[s.mask]-1
    raw = s.y[s.mask]
    stats, recovery, spectrum, trials = [], [], [], []
    for method, off_uas in predictions.items():
        off = off_uas/1000
        rng = np.random.default_rng(SEED)
        # Apply the prediction in visit space after the CCD detrending, just as in CV.
        def reduce(y):
            return reduce_many(s,y,method)-off

        y = reduce(raw[None])[0]
        powers = scan.scores(y[None])[0]
        spectrum.extend(dict(method=method,period_d=p,power=z) for p,z in zip(GRID,powers))
        model = s.x[s.mask] @ (s.reduce()[0]+solve(s.h,y)) + off
        def noisy(count, signal=None):
            signs = rng.choice([-1,1], size=(count,groups.max()+1))
            heights, days = [], []
            for start in range(0,count,256):
                sl = slice(start,start+256)
                ys = model+(raw-model)*signs[sl][:,groups]
                if signal is not None:
                    ys += signal[sl]
                power, best = scan.peak(reduce(ys))
                heights.append(power)
                days.append(best)
            return np.concatenate(heights),np.concatenate(days)

        null = noisy(nulls)[0]
        threshold = np.sort(null)[int(np.ceil(.99*(nulls+1)))-1]
        def fap(power):
            return (1+np.sum(null>=power))/(1+nulls)
        zero = noisy(nulls//2)[0]
        print(method,'peak', GRID[powers.argmax()], 'p', fap(powers.max()),flush=True)
        denom = np.sum((y-s.h@solve(s.h,y))**2)
        for p in periods:
            v = orbit(s.time,s.h,p)
            matrix = np.c_[s.h,v]
            coeff = np.linalg.pinv(matrix)[-4:].T
            power = 1-np.sum((y-matrix@solve(matrix,y))**2)/denom
            stats.append(dict(method=method, offset_uas=off_uas, peak_d=GRID[powers.argmax()],
                              peak_power=powers.max(), peak_p=fap(powers.max()), threshold99=threshold,
                              period_d=p, power=power, global_p=fap(power),
                              validating_nulls=len(zero), above_zero=int(sum(zero>threshold))))
            vccd = orbit(s.t,s.x,p)[s.mask]
            for a in AMPS:
                beta = circular(rng,n)*a/1000
                signal = beta@vccd.T
                change = (reduce(raw+signal)-y)@coeff
                gain = amplitude(change)*1000/a
                projection = np.sum(change*beta,axis=1)/np.sum(beta**2,axis=1)
                err = np.linalg.norm(change-beta,axis=1)*1000/a
                peak, best = noisy(n,signal)
                det = peak>threshold
                match = np.abs(best/p-1)<=MATCH
                alias = (np.abs(best/YEAR-1)<=MATCH)&~match
                recovery.append(dict(method=method,period_d=p,amplitude_uas=a,n=n,
                                     median_gain=np.median(gain),median_projection=np.median(projection),
                                     coefficient_error_p95=np.quantile(err,.95),
                                     above=int(sum(det)),recovered=int(sum(det&match)),
                                     annual_alias=int(sum(det&alias))))
                trials.append(pd.DataFrame(dict(method=method,period_d=p,amplitude_uas=a,
                              draw=np.arange(n),gain=gain,projection=projection,error=err,
                              peak=peak, best_d=best)))
    save(out,'search',stats)
    save(out,'spectrum',spectrum)
    save(out,'recovery',recovery)
    pd.concat(trials).to_csv(out/'trials.tsv.gz',sep='\t',index=False,float_format='%.12g',
                             compression={'method':'gzip','mtime':0})
    return stats, recovery
