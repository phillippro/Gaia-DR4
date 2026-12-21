"""Run with --demo or --input data.csv. See README for units and assumptions."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit, logsumexp
from scipy.optimize import brentq

parser = argparse.ArgumentParser()
mode = parser.add_mutually_exclusive_group(required=True)
mode.add_argument('--demo',action='store_true')
mode.add_argument('--input',type=Path)
parser.add_argument('--out',type=Path,default=Path('output'))
parser.add_argument('--seed',type=int,default=42)
args = parser.parse_args()
rng = np.random.default_rng(args.seed)
folder = args.out
folder.mkdir(exist_ok=True,parents=True)

def data(**cols):
    if args.demo:
        d=pd.DataFrame(cols)
        d.to_csv(folder/'synthetic.csv',index=False)
    else:
        d=pd.read_csv(args.input,float_precision='round_trip')
    d=d[list(cols)].astype(float)
    if d.empty or not np.isfinite(d.values).all():
        raise ValueError('Expected finite numeric rows. Check README.')
    for k in d:
        if k.startswith('err') and (d[k]<=0).any():
            raise ValueError('Errors must be positive')
    return d

def wls(X,y,s):
    A=np.asarray(X).T/np.asarray(s)[:,None]
    b=np.asarray(y)/s
    p,_,rank,_=np.linalg.lstsq(A,b,rcond=None)
    if rank<len(p): raise ValueError('Singular design')
    return p,float(np.sum((b-A@p)**2))

def emit(rows):
    df=pd.DataFrame(rows)
    if df.empty or not np.isfinite(df.values).all():
        raise ValueError('No finite output')
    df.to_csv(folder/'results.csv',index=False)
    print('SYNTHETIC' if args.demo else args.input)
    print(df.head().to_string(index=False))


n=800
d=data(mass=rng.uniform(.5,1.5,n),period=10**rng.uniform(2,4,n),q=10**rng.uniform(-3,-.5,n),feh=rng.normal(0,.2,n),eff=rng.uniform(.1,1,n),selected=rng.integers(0,2,n))
if not ((d.eff>0)&(d.eff<=1)).all(): raise ValueError('eff in (0,1]')
rows=[]
for cut in (0,1):
    a=d if not cut else d[d.selected==1]
    for (m,p,q),g in a.groupby([(a.mass>=1).astype(int),np.floor(np.log10(a.period)),np.floor(np.log10(a.q))]):
        w=1/g.eff
        rows.append([cut,m,p,q,len(g),w.sum(),w.sum()**2/(w@w),np.average(g.feh,weights=w)])
emit(pd.DataFrame(rows,columns=['cut','solar_or_higher','logP','logq','n','weighted','neff','feh']))
