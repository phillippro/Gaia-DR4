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


# Conditional eccentricity grid with externally supplied phase and argument.
def curve(M,e,w):
    E=M.copy()
    for _ in range(20): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return ((np.cos(E)-e)*np.cos(w)-np.sqrt(1-e*e)*np.sin(E)*np.sin(w))/(1-e*np.cos(E))+e*np.cos(w)
t=np.sort(rng.uniform(0,7000,180))
M=2*np.pi*t/2600
z=np.sin(t/430)
j=np.arange(len(t))%3
d=data(mean_rad=M,omega_rad=.6,rv=11*curve(M,.24,.6)+3*z+5*j+rng.normal(0,1,len(t)),err=1.,activity=z,inst=j)
rows=[]
for omit in [-1,*d.inst.unique()]:
    h=d if omit==-1 else d[d.inst!=omit]
    if h.empty: continue
    X=list(pd.get_dummies(h.inst,dtype=float).values.T)
    for act in (0,1):
        group=[]
        for e in np.linspace(0,.85,86):
            p,q=wls(X+([h.activity] if act else [])+[curve(h.mean_rad.values,e,h.omega_rad.values)],h.rv,h.err)
            group.append([omit,act,e,p[-1],q])
        rows.extend(group)
emit(pd.DataFrame(rows,columns=['omit','activity','e','K','chi2']))
