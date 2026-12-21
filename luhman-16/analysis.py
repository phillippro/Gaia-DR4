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


# Matched one-axis residuals after subtraction of a binary orbit.
t=np.sort(rng.uniform(0,2100,130))
c=.002*t+rng.normal(0,.08,len(t))
a=c+.42*np.sin(2*np.pi*t/214)+rng.normal(0,.1,len(t))
a[4]+=5
d=data(day=t,A=a,B=c+rng.normal(0,.1,len(t)),errA=.1,errB=.1,inst=np.arange(len(t))%2)
t=d.day.values
I=pd.get_dummies(d.inst,dtype=float).values.T
X=[*I,t-t.mean()]
s=np.hypot(d.errA,d.errB).values
y=(d.A-d.B).values
# EM under a fixed 95:5 mixture with a tenfold outlier scale.
for _ in range(15):
    p,_=wls(X,y,s)
    z=(y-p@X)/np.hypot(d.errA,d.errB)
    good=expit(np.log(190)-.495*z*z)
    s=np.asarray(np.hypot(d.errA,d.errB)/np.sqrt(good+.01*(1-good)))
pd.DataFrame(dict(day=t,inlier=good)).to_csv(folder/'weights.csv',index=False)
def scan(y):
    _,base=wls(X,y,s)
    rows=[]
    for P in np.unique(np.r_[np.arange(100,401,2),214]):
        phi=2*np.pi*t/P
        p,q=wls(X+[np.cos(phi),np.sin(phi)],y,s)
        rows.append([P,base-q,np.hypot(*p[-2:])])
    return np.array(rows)
grid=scan(y)
emit(dict(period=grid[:,0],gain=grid[:,1],amplitude=grid[:,2]))
# Conditional recovery in the residuals after removing the strongest mode.
w=2*np.pi*t/grid[grid[:,1].argmax(),0]
Z=X+[np.cos(w),np.sin(w)]
res=y-wls(Z,y,s)[0]@Z
rows=[]
for P in (160,214,300):
    for amp in (.05,.2,.5):
        wins=0
        for phase in np.arange(8)*np.pi/4:
            g=scan(res+amp*np.sin(2*np.pi*t/P+phase))
            best=g[g[:,1].argmax()]
            wins+=int(abs(best[0]/P-1)<.05 and best[1]>20)
        rows.append([P,amp,wins/8])
pd.DataFrame(rows,columns=['period','amp_mas','fraction']).to_csv(folder/'recovery.csv',index=False)
