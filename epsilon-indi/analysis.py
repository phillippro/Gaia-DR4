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


t=np.linspace(-3,3,80)
r=320*np.cos(2*np.pi*t/7)
c=2*t+.3*t*t+rng.normal(0,.6,len(t))
d=data(year=t,Ba=c-.4*r+rng.normal(0,.5,len(t)),Bb=c+.6*r+rng.normal(0,.5,len(t)),errA=.5,errB=.5,common=.6)
x=d.year-d.year.mean()
rows=[]
for q in np.linspace(.1,1.5,701):
    f=q/(1+q)
    s=np.sqrt(((1-f)*d.errA)**2+(f*d.errB)**2+d.common**2)
    p,chi=wls([np.ones(len(x)),x,x*x/2],(1-f)*d.Ba+f*d.Bb,s)
    rows.append([q,p[2],chi+2*np.log(s).sum()])
r=np.array(rows)
emit(dict(q=r[:,0],acceleration=r[:,1],deviance=r[:,2],weight=np.exp(-.5*r[:,2]-logsumexp(-.5*r[:,2]))))
