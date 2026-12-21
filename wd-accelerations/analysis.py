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


t=np.r_[-24.,np.linspace(-3,3,55)]
c=.02*t*t+3*t
d=data(year=t,wd=c+.8*np.cos(2*np.pi*t/8)+rng.normal(0,.08,len(t)),ref=-.5*c+rng.normal(0,.08,len(t)),errW=.08,errR=.08,ratio=2.)
x=d.year.values-d.year.mean()
# Stack both components. ratio fixes their opposite accelerations.
o=np.ones(len(x));z=o*0
X=[np.r_[o,z],np.r_[x,z],np.r_[z,o],np.r_[z,x],np.r_[x*x,-x*x/d.ratio]]
y=np.r_[d.wd,d.ref];s=np.r_[d.errW,d.errR]
_,base=wls(X,y,s)
rows=[]
for P in np.geomspace(2,80,241):
    w=2*np.pi*x/P
    p,chi=wls(X+[np.r_[np.cos(w),z],np.r_[np.sin(w),z]],y,s)
    rows.append([P,base-chi,np.hypot(*p[-2:])])
emit(pd.DataFrame(rows,columns=['period_yr','gain','amp_mas']))
