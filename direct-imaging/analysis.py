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


n=4000
d=data(target=np.repeat([1,2],n//2),P=rng.uniform(4,9,n),a=rng.uniform(2,4,n),e=rng.uniform(0,.7,n),i=np.rad2deg(np.arccos(rng.uniform(-1,1,n))),omega=rng.uniform(0,360,n),tp=rng.uniform(2020,2026,n),plx=np.repeat([60.,110.],n//2),dm=rng.uniform(9,15,n),year=2028.,iwa=100.,owa=700.,limit=10.,slope=5.)
rows=[]
for (key,year),g in d.groupby(['target','year']):
    if not ((g.e>=0)&(g.e<1)&(g.P>0)&(g.a>0)&(g.plx>0)&(g.iwa>0)&(g.owa>g.iwa)).all(): raise ValueError('invalid orbit or working angles')
    M=(2*np.pi*(year-g.tp)/g.P+np.pi)%(2*np.pi)-np.pi
    l=-np.pi*np.ones(len(g));h=-l
    for _ in range(54):
        E=(l+h)/2
        low=E-g.e*np.sin(E)<M
        l=np.where(low,E,l);h=np.where(low,h,E)
    w=np.deg2rad(g.omega)
    x=g.a*(np.cos(E)-g.e);y=g.a*np.sqrt(1-g.e**2)*np.sin(E)
    s=g.plx*np.hypot(x*np.cos(w)-y*np.sin(w),(x*np.sin(w)+y*np.cos(w))*np.cos(np.deg2rad(g.i)))
    ok=(s>=g.iwa)&(s<=g.owa)
    detect=ok&(g.dm<=g.limit+g.slope*np.log10(np.maximum(s/g.iwa,1)))
    rows.append([key,year,len(g),*np.percentile(s,[16,50,84]),ok.mean(),detect.mean()])
emit(pd.DataFrame(rows,columns=['target','year','n','p16','median','p84','geometry','visible']).sort_values('visible',ascending=False))
