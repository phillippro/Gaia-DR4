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


n=100
d=data(id=np.arange(n),lam=rng.normal(0,28,n),errLam=6.,spin=rng.uniform(50,90,n),errSpin=5.,orbit=88.,outer=rng.uniform(0,180,n),selection=rng.uniform(.3,1,n))
def angle(i,j,dl):
    return np.rad2deg(np.arccos(np.clip(np.cos(i)*np.cos(j)+np.sin(i)*np.sin(j)*np.cos(dl),-1,1)))
rows=[]
for r in d.itertuples():
    if not 0<r.selection<=1: raise ValueError('invalid selection')
    i=np.deg2rad(rng.normal(r.spin,r.errSpin,4096))
    i=i[(i>=0)&(i<=np.pi)]
    i=np.where(rng.random(len(i))<.5,i,np.pi-i)
    j=np.deg2rad(r.orbit)
    psi=angle(i,j,np.deg2rad(rng.normal(r.lam,r.errLam,len(i))))
    mutual=angle(j,np.deg2rad(r.outer),rng.uniform(-np.pi,np.pi,len(i)))
    rows.append([r.id,*np.percentile(psi,[16,50,84]),np.mean(psi>30),np.mean(mutual>30),1/r.selection])
emit(pd.DataFrame(rows,columns=['id','lo','median','hi','psi_gt30','mutual_gt30','weight']))
