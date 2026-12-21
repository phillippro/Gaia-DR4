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


n=400
r=10**rng.uniform(2,4.6,n)
v=29.785*np.sqrt(1.4/r)
bad=rng.random(n)<.12
d=data(au=r,msun=1.4,east=v*rng.normal(0,.6,n)+bad*2,north=v*rng.normal(0,.5,n),perspE=.01,perspN=.02,flag=bad.astype(int))
if (d[['au','msun']]<=0).any().any(): raise ValueError('positive mass and separation required')
u=np.hypot(d.east-d.perspE,d.north-d.perspN)/(29.785*np.sqrt(d.msun/d.au))
rows=[]
for clean in (0,1):
    for l,h in zip([0,1000,5000,10000],[1000,5000,10000,np.inf]):
        a=u[(d.au>=l)&(d.au<h)&((d.flag==0)|(clean==0))].values
        if len(a):
            lo,hi=np.percentile([np.median(rng.choice(a,len(a))) for _ in range(500)],[16,84])
            rows.append([clean,l,len(a),np.median(a),lo,hi,np.mean(a>np.sqrt(2))])
emit(pd.DataFrame(rows,columns=['clean','lower_au','n','median','p16','p84','fast_fraction']))
