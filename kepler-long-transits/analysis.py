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


# Two observed centres. Circular, small-planet, short-duration approximation.
d=data(t1=[2455000.],t2=[2455720.],duration_h=[12.],err_h=[1.],rho=[1.4],b=[.4],alpha1=[.08],alpha_obs=[.1],err_mas=[.06],after=[2461500.],nmax=[20])
rows=[]
for j,r in enumerate(d.itertuples()):
    if not (r.t2>r.t1 and 0<=r.b<1 and r.rho>0 and r.nmax>=1): raise ValueError('invalid transit pair')
    for k in range(1,int(r.nmax)+1):
        P=(r.t2-r.t1)/k
        T=(3*P*86400/(np.pi**2*6.6743e-11*r.rho*1000))**(1/3)*np.sqrt(1-r.b**2)/3600
        alpha=r.alpha1*(P/365.25)**(2/3)
        score=((T-r.duration_h)/r.err_h)**2+((alpha-r.alpha_obs)/r.err_mas)**2
        next_t=r.t2+max(1,int(np.floor((r.after-r.t2)/P))+1)*P
        rows.append([j,k,P,T,alpha,score,next_t,next_t-T/48,next_t+T/48])
emit(pd.DataFrame(rows,columns=['pair','cycles','P','T_h','alpha','chi2','next','start','end']).sort_values(['pair','chi2']))
