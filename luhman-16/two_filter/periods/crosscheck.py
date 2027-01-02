"""Audit the period-dependent fits with independent optimization and deeper searches."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from multiprocessing import get_context
import numpy as np
from foundation import (Injection, KEEP, LAWS, LL, PUB, SPARSE, TARGET, VAR, geometry,
                        noise, peak_list, sample, search, threads, tsv)
from dense_check import Dense, independent_fit
from model import survey

CHECKS = (10.,28.31,45.90605839,100.,182.625,TARGET,300.,365.25,400.)
SUB = (10.,45.90605839,365.25,400.)
AMPLITUDES = (.245,.41,.80)
N = 3


@lru_cache(None)
def data(variant):
    d = sample(variant)
    return d,Dense(d)


def draw(d,p,h,law,level):
    base,signs = noise(d,law,151,0,N)
    inj = Injection(d,geometry(151,0,N),signs,h,p)
    return inj.add(base,level/inj.alpha)


def matrix(task):
    v,p,law,h = task
    d,dense = data(v)
    y = d['y'] if h<0 else draw(d,p,h,law,.41)[h]
    states,peaks,_ = search(d,y,p)
    gain,host,days,_ = peak_list(peaks)
    work = [(-1,p),(0,p),(1,p),(int(host[0]),float(days[0]))]
    rows = []
    for j,(who,at) in enumerate(work):
        if h<0 and p!=10. and j in (0,3):
            continue
        state = states[0,j]
        values = [independent_fit(d,dense,y,who,at,w) for w in (False,True)]
        ll,params,var,_ = max(values,key=lambda z:z[0])
        rows.append(dict(variant=v,law=law,injected='AB-'[h],trial_period=p,
                         model=('null','A','B','peak')[j],fit_host='AB-'[who],
                         fit_period=at if who>=0 else '',compiled_ll=state[LL],
                         scipy_ll=ll,delta_2loglike=2*(ll-state[LL]),
                         delta_P_yr=params[0]-state[0],max_delta_variance=max(abs(var-state[VAR])),
                         evaluations=sum(z[-1] for z in values)))
    return rows


def depth(task):
    v,p,law,h = task
    d,_ = data(v)
    y = np.concatenate([draw(d,p,h,law,a) for a in AMPLITUDES])
    result = survey(d,y,keep=512)
    scores = result['peaks']
    gain,wh,days,rank = peak_list(scores)
    rows = []
    for i,(hf,k) in enumerate(result['audit'][:,:2].astype(int)):
        sf = scores[i,hf,k]
        full = sf[2]
        count = int(result['audit'][i,4])
        if count>=512 or full<gain[i]-1.e-7 or full!=np.nanmax(scores[i,:,:,2]):
            raise ValueError('Invalid full shortlist')
        rows.append(dict(variant=v,law=law,host='AB'[h],period_d=p,
                         mas=AMPLITUDES[i//N],trial=i%N,short_host='AB'[wh[i]],
                         short_period=days[i],short_score=gain[i],short_rank=rank[i],
                         full_host='AB'[hf],full_period=sf[0],full_score=full,full_rank=k+1,
                         n_maxima=count,changed=int(full>gain[i]+1.e-7),
                         short_match=int(wh[i]==h and abs(1./days[i]-1./p)<.5/d['span']),
                         full_match=int(hf==h and abs(1./sf[0]-1./p)<.5/d['span'])))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tests',nargs='+',choices=('matrix','depth'),default=['matrix','depth'])
    args = parser.parse_args()
    PUB.mkdir(parents=True,exist_ok=True)
    for name in args.tests:
        tasks = []
        for v in ('joint','combined','clean'):
            periods = (CHECKS if name=='matrix' else SPARSE) if v=='joint' else SUB
            for p in periods:
                if name=='matrix':
                    tasks.append((v,p,'observed',-1))
                tasks.extend((v,p,law,h) for law in LAWS for h in (0,1))
        with ProcessPoolExecutor(threads(),mp_context=get_context('fork')) as pool:
            rows = [r for block in pool.map(matrix if name=='matrix' else depth,tasks) for r in block]
        if name=='matrix':
            delta = np.array([x['delta_2loglike'] for x in rows])
            print('Independent fits',len(rows),'min/max 2deltaLL',delta.min(),delta.max(),
                  'absolute >0.001',np.sum(abs(delta)>.001))
        else:
            print('Expanded search',len(rows),'changes',sum(r['changed'] for r in rows),
                  'frequency/host changes',sum(r['short_match']!=r['full_match'] for r in rows))
        tsv(PUB/(name+'.tsv'),rows)


if __name__=='__main__':
    main()
