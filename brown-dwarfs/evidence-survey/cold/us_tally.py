"""Reduce K2 occurrence-conditional recovery and randomized maxima in situ."""
from select_list import *
from pathlib import Path
import numpy as np
from collections import defaultdict
from glob import glob
import os,sys
from functools import lru_cache
F=P/'upper'/'boxes'
RF=F/'tables'
def data(pat):return [r for p in sorted(F.glob(pat))for r in rd(p)]
@lru_cache(None)
def cutoff(mode,opt):
    code='detrend'if opt=='fast'else ('flips'if mode=='null6'else 'other')
    scheme='night'if code=='flips'else 'half'
    v=data(f'null_{code}_{mode}_core_{opt}_{scheme}_*.csv')
    N={'flips':3072,'other':1024,'detrend':1280}[code]
    assert len(v)==len(set((r['seed'],r['draw'])for r in v))==N
    y=np.array([float(r['normal'])for r in v])
    rank=int(np.ceil(.99*(N+1)))
    top=np.sort(y)[rank-1]
    used=rd(F/f'scan_{mode}_core_{opt}_1.csv')[0]
    obs=float(used['score'])/float(used['scatter'])
    return dict(mode=mode,flt=opt,scheme=scheme,n=N,cut=top,rank=rank,count=(y>=obs).sum(),
                global_tail=(1+sum(y>=obs))/(1.+N),obs=obs,period=used['P'])
def job(tag):
    h=defaultdict(list);blocks=[];seen=set()
    for path in sorted((F/'injections').glob(tag+'_*.csv')):
        g=rd(path);B=g[0]
        N=len(g);assert N==256 and len(set(r['draw']for r in g))==N
        assert len(set(r['seed']for r in g))==1 and B['seed']not in seen
        seen.add(B['seed'])
        mode=B['mode'];opt='fast'if tag.startswith('fast')else 'main'
        d=cutoff(mode,opt)
        f=lambda k:np.array([float(r[k])for r in g])
        det=f('normal')>d['cut']
        strict=det&(f('matched')==1)
        stable=strict&(f('dom')<.60)&(f('nloss')>=3)
        ncap=(f('events')>=3)
        assert np.all(ncap>=strict)
        assert max(f('error'))<1.e-6 and max(f('fraction'))<1.0000001
        p=f('period')
        for lo,hi in [(.45,15.),(.45,1.),(1.,3.),(3.,7.),(7.,15.)]:
            keep=(p>=lo)&(p<hi)
            for k in ['all','nongrazing']:
                use=keep if k=='all'else keep&(f('full')==1)
                if not use.any():continue
                aux={q:B[q]for q in ['tag','mode','rad','flux','k','rep','seed']}
                aux.update(lo=lo,hi=hi,cond=k,n=int(use.sum()),ideal=B['ideal'],cut=d['cut'],mChord=np.mean(f('loss')[use]),
                    duration=np.mean(f('D')[use]),n3=int(sum(ncap[use])),det=int(sum(det[use])),exact=int(sum(strict[use])),
                    alias=int(sum((det&(f('harmonic')==1))[use])),secure=int(sum(stable[use])),check=max(f('error')))
                blocks.append(aux)
    expected=dict(primary=72,robust=32,light=32,fastgrid=60,fastcontrols=48,fastsize=32,fastflux=40)
    assert len(seen)==expected[tag],(tag,len(seen))
    RF.mkdir(exist_ok=True)
    save(RF/f'summary_{tag}.csv',blocks)
    ids={(r['mode'],'fast'if tag.startswith('fast')else 'main')for r in blocks}
    save(RF/f'threshold_{tag}.csv',[cutoff(*k)for k in sorted(ids)])
    print(tag,len(seen),len(blocks),flush=True)
if __name__=='__main__':
    job(sys.argv[1].split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))])
