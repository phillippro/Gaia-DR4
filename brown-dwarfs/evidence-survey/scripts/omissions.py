"""Matched-data leave-one-epoch comparisons and independent re-reductions.
Every data change gets its own null integral. A given exposure enters only once.
"""
from sample import *
from draws import load,write
from scipy.linalg import block_diag
def options():
    result=[]
    for k in ['206893','190406','72946']:
        d=config(k)
        # Unique dates for GRAVITY including c on HD 206893.
        for t,b in zip(d['ti'][d['cams']=='GRAVITY'],d['bb'][d['cams']=='GRAVITY']):
            result.append((k,'single_B' if b else 'single_c',[float(t)]))
    result.extend([('206893','season2019',[58681.392,58708.16]),
        ('206893','season2024',[60428.381,60461.388,60462.327,60485.334,60491.191,60509.364,60515.246,60516.263]),
        ('206893','repair6',[]),('206893','all6',[]),('206893','all4',[])])
    return result
def add(d,t,xy,cv,name='GRAVITY',isB=True):
    assert t not in d['ti']
    d['ti']=np.r_[d['ti'],t];d['xy']=np.r_[d['xy'],xy]
    d['ci']=block_diag(d['ci'],cv);d['keep']=np.r_[d['keep'],True,True]
    d['cams']=np.append(d['cams'],name);d['bb']=np.r_[d['bb'],isB]
def modified(k,mode,dates):
    d=config(k)
    if dates:return omit_image(d,dates)
    with open(D/'inputs'/'reductions.csv') as f:
        r=[q for q in csv.DictReader(f) if q['order']==mode[-1]]
    for row in r:
        t=float(row['mjd'])
        e,n,x,y,rho=[float(row[key]) for key in ['east','north','err_e','err_n','rho']]
        cv=np.array([[x*x,x*y*rho],[x*y*rho,y*y]])
        if t==59454.125:add(d,t,[e,n],cv,isB=False)
        elif mode.startswith('all'):
            i,=np.flatnonzero(d['ti']==t);sl=slice(2*i,2*i+2)
            d['xy'][sl]=[e,n];d['ci'][sl,sl]=cv
    assert np.sum(d['cams']=='GRAVITY')==17
    return d
def go(i,rep=0):
    k,mode,dates=options()[i];folder='omit%02d'%i
    d=modified(k,mode,dates)
    print(k,mode,dates,flush=True)
    for j in (0,2):
        run(k,j,240000+2*i+j//2+1000*rep,490 if rep==0 else 610,
            'rwalk' if rep==0 else 'rslice',1. if rep==0 else .94,'base',None,folder,.085,60,d)
    summarize(i)
def summarize(i):
    k,mode,dates=options()[i];folder='omit%02d'%i
    X0,M0,w0,z0,Z0,E0=load(k,0,[folder]);X,M,w,z,Z,E=load(k,2,[folder])
    q=M[:,8]
    half=(q>=470)&(q<=540)
    r=dict(hd=k,task=i,mode=mode,omitted='|'.join(map(str,dates)),logz_null=z0,logz_B=z,delta=z-z0,
         error=np.sqrt(E0@E0/len(E0)**2+E@E/len(E)**2),runs=len(Z),spread=np.ptp(Z-Z0),
         p470_540=w@half,near277=w@(abs(q/277.59-1.)<.05),p15_30=w@((q>=15)&(q<=30)))
    write('omit%02d'%i,[r]);print(r)
if __name__=='__main__':
    import sys
    go(*[int(q) for q in sys.argv[1:]])

