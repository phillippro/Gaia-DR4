"""Blind search diagnostics and sensitivity of the observed fit to correlated errors."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import numpy as np
from model import (BENCH, DIR, KEEP, LL, MODELS, TARGET, VAR, Injection, evaluate, geometry,
                   initialise, join, noise, observed, survey, wave)
from reduce import tsv


def scan_all(d):
    """Retain screening scores and profile every grid frequency in the data."""
    r = survey(d,d['y'],screen=True)
    base = r['states'][0,0]
    rows = []
    for k,f in enumerate(r['frequency']):
        row = dict(frequency_d=f,period_d=1./f)
        for h,host in enumerate('AB'):
            x = wave(d,h,1./f)
            values = [evaluate(d,p,design=x,tol=2.e-7)[0][LL]
                      for p in (base,d['starts'][1])]
            row[f'screen_{host}'] = r['screen'][0,h,k]
            row[f'profile_{host}'] = 2*(max(values)-base[LL])
        rows.append(row)
    return rows


def compare(arg):
    v,tag,h = arg
    d = initialise(join(**MODELS[v]))
    y = d['y']
    if tag!='observed':
        base,signs = noise(d,tag,44,0,4)
        if h<0:
            y = base[3]
        else:
            y = Injection(d,geometry(44,0,4),signs,h,TARGET).add(base,BENCH)[h]
    result = survey(d,y,keep=512)
    p = result['peaks'][0]
    ix = np.unravel_index(np.argmax(p[:,:KEEP,2]),(2,KEEP))
    a,b = result['audit'][0,:2].astype(int)
    return dict(variant=v,law=tag,injected='AB-'[h],short_host='AB'[ix[0]],
                short_period=p[ix][0],short_gain=p[ix][2],n_all=int(result['audit'][0,4]),
                full_host='AB'[a],full_period=p[a,b,0],full_gain=p[a,b,2],rank=b+1)


def correlation():
    rows = []
    for drift in [False,True]:
        for rho in np.arange(20)*.05:
            d = initialise(join(drift=drift,rho=rho))
            o = observed(d)
            r = d['diag'][d['ng']:,0].reshape(12,2,2)
            resid = np.corrcoef(r[:,0,:].ravel(),r[:,1,:].ravel())[0,1]
            s = o['null']['noise_mas']
            rows.append(dict(drift=int(drift),rho=rho,lnL=o['null']['log_likelihood'],
                             F814W=s['F814W'],F606W=s['F606W'],shared=s['hst_shared'],
                             residual_corr=resid,A=o['fixed'][0],B=o['fixed'][1],
                             host=o['peak_host'],period_d=o['peak_days'],peak=o['peak_gain']))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=DIR/'work/publish')
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    tasks = [(v,'observed',-1) for v in MODELS]
    tasks.extend((v,t,h) for v in MODELS for t in ['grouped','mixture'] for h in [-1,0,1])
    workers = int(os.environ.get('SLURM_CPUS_PER_TASK',1))
    with ProcessPoolExecutor(workers) as pool:
        checks = list(pool.map(compare,tasks))
    tsv(args.out/'search.tsv',checks)
    print('Full and shortlist differ',sum(r['full_gain']>r['short_gain']+1.e-7 for r in checks))
    corr = correlation()
    tsv(args.out/'correlation.tsv',corr)
    scan = scan_all(initialise(join()))
    tsv(args.out/'scan.tsv',scan)
    print('Full grid maxima',*(max(r[f'profile_{h}'] for r in scan) for h in 'AB'))


if __name__=='__main__':
    main()
