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


n=200
d=data(pid=np.arange(n),dx=rng.uniform(-25,25,n),dy=rng.uniform(-25,25,n),pmx=2.,pmy=-1.,dt=10.,err=.3)
if args.demo:
    d.loc[:4,["dx","dy"]]=[.07,-.02]
    d.to_csv(folder/"synthetic.csv",index=False)
# Candidate pairs use tangent plane offsets, pulsar minus stellar PM.
x=d.dx-d.pmx*d.dt/1000
y=d.dy-d.pmy*d.dt/1000
rows=[]
for angle in np.arange(12)*np.pi/6:
    rows.append(np.hypot(x-10*np.cos(angle),y-10*np.sin(angle))<3*d.err)
emit(dict(pid=d.pid,sep_arcsec=np.hypot(x,y),sigma=np.hypot(x,y)/d.err,shift_rate=np.mean(rows,axis=0)))
