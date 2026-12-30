"""All sixteen physical response masks from common matched draws.

Gaia and Hipparcos share fitted positions, parallax and motion. Their
joint change is obtained from the joint likelihood already stored.
The companion only enters a relative c-A field if A is the host. The
integrated stellar velocity term and this image contribution enter as
conditional differences at the same outer state.
"""
import numpy as np
import os,sys,csv
from pathlib import Path
from itertools import permutations
from scipy.special import logsumexp
D=Path(__file__).resolve().parents[1]
T=D/'tables';O=D/'outputs'/'matched'
def save(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
def read(path):
    with path.open() as f:return list(csv.DictReader(f))
def solve(name):
    rs=read(T/('mtloc_'+name+'.csv'))
    modes=sorted(set(t['window'] for t in rs));n=int(rs[0]['n'])
    with np.load(O/(name+'.npz')) as d:
        ix=d['idx'];b=d['B']
        ok=np.isfinite(b)
        assert np.all(~np.isnan(b)) and ok.any()
        vec=[d[t][ok] for t in ('B','plus_Gaia','plus_Hip','plus_scan')]
        corr=d['plus_c'][ok]-b[ok];rv=d['plus_RV'][ok]-b[ok]
        np.testing.assert_allclose(d['A'][ok],vec[3]+corr+rv,rtol=2.e-11,atol=2.e-7)
        allow={s:d['add_'+s][ok] for s in modes}
    base={k:rs[0][k] for k in 'key case hd tag source seed rep r n interval'.split()}
    out=[]
    match={0:'B',1:'plus_Gaia',2:'plus_Hip',3:'plus_scan',4:'plus_RV',8:'plus_c',11:'plus_scan_c',12:'plus_RV_c',15:'A'}
    for s,w in allow.items():
        z={};data=[]
        for j in range(16):
            v=vec[j&3]+(rv if j&4 else 0.)+(corr if j&8 else 0.)+w
            t=logsumexp(v);assert np.isfinite(t)
            pr=np.exp(v-t);weight=np.bincount(ix[ok],weights=pr)
            y=t-np.log(n);z[j]=y
            row=dict(base,window=s,mask=j,ell=y,BF=np.exp(y),ess=1./(pr@pr),parent=1./(weight@weight),
                    peak=weight.max(),drop=np.exp(y)*(1.-weight.max()),flag=int(weight@weight>.01 or weight.max()>.05))
            if j in match:
                other,=[x for x in rs if x['method']==match[j] and x['window']==s]
                assert abs(y-float(other['ell']))<1.e-7
                assert abs(row['peak']-float(other['parent_peak']))<1.e-7
            out.append(row);data.append(row)
        vals=np.empty((24,4))
        for i,p in enumerate(permutations(range(4))):
            j=0
            for bit in p:
                k=j+(1<<bit);vals[i,bit]=z[j]-z[k];j=k
        np.testing.assert_allclose(vals.sum(1),z[0]-z[15],atol=1.e-9)
        summary=dict(base,window=s,lnBA=z[0]-z[15],BA=np.exp(z[0]-z[15]),B0=np.exp(z[0]),A0=np.exp(z[15]),
                     min_parent=min(u['parent'] for u in data),max_peak=max(u['peak'] for u in data),
                     caution=max(u['flag'] for u in data))
        for i,key in enumerate(['gaia','hip','rv','image_c']):
            summary[key]=vals[:,i].mean()
            summary[key+'_first']=z[0]-z[1<<i]
            summary[key+'_last']=z[15-(1<<i)]-z[15]
            summary[key+'_min']=min(vals[:,i]);summary[key+'_max']=max(vals[:,i])
        yield data,summary
def main():
    menus=sys.argv[1].split(',')
    index=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    keys,tag,interval=menus[index].split(':')
    rkey=keys.replace('.','_')+'_'+tag+'_'+interval
    allrows=[];sums=[]
    for rep in range(3):
        for rows,summary in solve(rkey+'_'+str(rep)):
            allrows.extend(rows);sums.append(summary)
    save(T/('mtresp_'+rkey+'.csv'),allrows);save(T/('mtavg_'+rkey+'.csv'),sums)
    print(rkey,len(sums),flush=True)
if __name__=='__main__':main()
