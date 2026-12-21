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


n=6000
d=data(P=np.full(n,3.),K=rng.normal(150,3,n),ecc=.05,donor=rng.uniform(.6,1,n),incl=np.rad2deg(np.arccos(rng.random(n))),disc=rng.uniform(0,.7,n),plx=2.,alpha=.06,err=.02)
rows=[]
for r in d.itertuples():
    if not (0<r.incl<180 and 0<=r.disc<=1 and 0<=r.ecc<1 and min(r.P,r.K,r.donor,r.plx)>0): raise ValueError('unphysical input')
    f=1.03615e-7*r.P*r.K**3*(1-r.ecc**2)**1.5
    m=brentq(lambda m:m**3*np.sin(np.deg2rad(r.incl))**3/(m+r.donor)**2-f,0,1e10)
    a=((m+r.donor)*(r.P/365.25)**2)**(1/3)
    alpha=r.plx*a*abs(m/(m+r.donor)-r.disc)
    rows.append([r.incl,r.disc,m,alpha,-.5*((alpha-r.alpha)/r.err)**2])
x=np.array(rows)
emit(dict(incl=x[:,0],disc=x[:,1],mass=x[:,2],alpha=x[:,3],weight=np.exp(x[:,4]-logsumexp(x[:,4]))))
