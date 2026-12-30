"""Coherent and seasonal photometry diagnostics. Never assign a period
to the primary solely from a TESS aperture. Report the two flux streams
separately and record how much sine power each nuisance projection removes.
"""
from pathlib import Path
import numpy as np
import os,sys,csv
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'paired'))
from likelihood import T,read,write
data=read(D.parent/'results'/'tess_stars_bins.csv')
tests={'g239':[30.08274158,30.0936,51.40207,14.1192,40.6246,121.75,122.2239],
       'hd107692':[10.899,16.70191,54.4,143.3],'hd37216':[46.,39.6,21.4578,29.633,54.60]}
for x in tests.values():x.extend([13.7,27.4])
def columns(k):
    a=np.array([[float(x[h]) for h in ('sector','t','sap','pdc','dx','dy','cx','cy','bg')] for x in data if x['key']==k])
    assert np.all(np.diff(a[:,1])>0.)
    cuts=np.r_[0,np.flatnonzero(np.diff(a[:,1])>8.)+1,len(a)]
    chunks=[a[l:h] for l,h in zip(cuts,cuts[1:])]
    return a,chunks
def nuisance(a,mask):
    s,t,*_=a.T;sector=np.unique(s);n=len(sector)
    Y=a[:,2:4].copy()
    G=[];scale=np.ones(len(t))
    for z in sector:
        use=s==z
        hr=(t-np.mean(t[use]))/13.
        g=[use*1.]
        if mask in ('trend','point','center'):g.append(hr*use)
        if mask=='point':ix=[4,5,8]
        elif mask=='center':ix=[6,7,8]
        else:ix=[]
        for j in ix:
            x=a[:,j]
            if np.ptp(x[use])>1.e-10:g.append(use*(x-np.median(x[use]))/np.std(x[use]))
        G.extend(g)
    x=np.column_stack(G)
    q,r=np.linalg.qr(x,mode='reduced')
    assert min(abs(np.diag(r)))>1.e-5
    return q,Y-q@(q.T@Y)
def frame(a,tag):
    q,y=nuisance(a,tag)
    mat=a[:,1]+2457000.-2455300.
    return mat,q,y
def batch(t,q,y,f):
    ph=T*f[:,None]*t
    h=np.cos(ph);k=np.sin(ph)
    N=np.column_stack((h.T,k.T));N-=q@(q.T@N)
    u,v=np.split(N.T,2,axis=0)
    a=np.sum(u*u,axis=1);b=np.sum(u*v,axis=1);c=np.sum(v*v,axis=1)
    z=u@y;w=v@y;det=a*c-b*b
    assert np.all(det>0)
    l=(c[:,None]*z-b[:,None]*w)/det[:,None]
    r=(a[:,None]*w-b[:,None]*z)/det[:,None]
    power=(l*z+r*w)/(y*y).sum(0)
    frac=(a+c)/len(t)
    low=(a+c-np.hypot(a-c,2*b))/len(t)
    return power,l,r,frac,low
def check(t,q,y,f,v):
    err=[]
    for j in (0,len(f)//2,-1):
        u=T*t*f[j]
        m=np.c_[q,np.cos(u),np.sin(u)]
        x=np.linalg.lstsq(m,y,rcond=None)[0]
        diff=1.-((y-m@x)**2).sum(0)/(y*y).sum(0)
        err.append(np.max(abs(v[0][j]-diff)))
        err.append(np.max(abs(np.c_[v[1][j],v[2][j]]-x[-2:].T)))
    assert max(err)<1.e-6
    return max(err)
def scan(k,name,a,tag,dense):
    t,q,y=frame(a,tag)
    spans=np.ptp(t);f=1./np.array(tests[k]);n0=len(f)
    # Keep these exact periods even when too long for a short segment.
    grid=np.linspace(max(1./150.,1./spans),1.,1+int(np.ceil(spans*6))) if dense else []
    f=np.r_[f,grid]
    blocks=[batch(t,q,y,f[i:i+224]) for i in range(0,len(f),224)]
    v=[np.concatenate(z,axis=0) for z in zip(*blocks)]
    err=check(t,q,y,f,v)
    out=[];pk=[]
    for j,key in enumerate(['sap','pdc']):
        x=v[0][:,j]
        z=dict(key=k,series=key,set=name,columns=tag,n=len(t),span=spans,rank=q.shape[1],t0=a[0,1],t1=a[-1,1],
              rms=np.std(y[:,j]),sectors=' '.join(map(str,np.unique(a[:,0]).astype(int))),nf=len(grid),check=err)
        def row(i):
            return dict(**z,P=1./f[i],power=x[i],K=np.hypot(v[1][i,j],v[2][i,j]),
                phase=np.arctan2(v[2][i,j],v[1][i,j])/T,transfer=v[3][i],min_response=v[4][i],
                ratio=float(np.sum(x[n0:]>=x[i])/len(grid)) if dense else np.nan)
        for l in range(n0):out.append(row(l))
        if dense:
            best=[]
            for l in np.argsort(x[n0:])[::-1]+n0:
                if all(abs(f[l]-w)>1./spans for w in best):
                    best.append(f[l]);pk.append(dict(**row(l),order=len(best)))
                    if len(best)>=5:break
    return out,pk
def work(key,tag):
    A,blocks=columns(key);pred=[];peaks=[]
    forms=[('all',A,True)]+[('season'+str(i+1),a,True) for i,a in enumerate(blocks)]
    forms+=[('omit'+str(int(i)),A[A[:,0]!=i],False)for i in np.unique(A[:,0])]
    for lab,z,full in forms:
        t,p=scan(key,lab,z,tag,full);pred+=t;peaks+=p
    h=D/'photometry';h.mkdir(exist_ok=True)
    write(h/('trial_'+key+'_'+tag+'.csv'),pred)
    write(h/('peak_'+key+'_'+tag+'.csv'),peaks)
    print(key,tag,len(pred),len(peaks),max(r['check'] for r in pred))
if __name__=='__main__':
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    if len(sys.argv)>1:
        for k in tests:
            a=columns(k)[0]
            for t in ['raw','trend','point','center']:
                u,_=scan(k,'test',a,t,False)
                assert len(u)==len(tests[k])*2
        print('validated')
    else:work(list(tests)[i//4],['raw','trend','point','center'][i%4])
