"""Time-averaged OIFITS phase differences for CD-35 2722 and HD 30003.
Never take an average over a rotating baseline prior to rephasing.
The 2023 public visibility products in the time window include swapped
standard frames only. Fit relative phase slopes under Earth rotation.
"""
import numpy as np,csv,itertools,sys
from pathlib import Path
from scipy.optimize import minimize_scalar,least_squares,minimize
from scipy.ndimage import maximum_filter
D=Path(__file__).resolve().parent
MAS=1.e6*np.pi/180./3600000.
SOURCES=[[0,3,4],[6,7,8,9]]
CAL=[[17,18,19,20],[21,22]]
PUBLISHED=np.array([[-2416.292,-1440.827],[-2381.907,-1442.561]])
CAL0=np.array([[3933.,38.],[3953.4,41.1]])
def save(name,rows):
    with open(D/(name+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
def get(yr):
    a={}
    with np.load(D/'cd_coherent.npz') as archive:
        for i in SOURCES[yr]+CAL[yr]:
            r={k.split('_')[1]:archive[k] for k in archive.files if k.startswith('i%d_'%i)}
            i0=0 if i in SOURCES[yr] else 1
            s=1-2*int(r['swap']);center=[PUBLISHED[yr],CAL0[yr]][i0]
            A=np.column_stack([r['u'],r['v']])*MAS
            F=np.zeros((len(A),4));F[:,i0*2:i0*2+2]=s*A
            r.update(A=A,F=F,base=A@(s*center-r['xy']),sign=s)
            a[i]=r
    return a
def cross(a,i,j,lo=2.04,hi=2.41,normalized=True,full=False,nt=32):
    # Average *differences*, not the products of independently summed spectra.
    for ni in range(len(a[i]['raw'])//6):
        for nj in range(len(a[j]['raw'])//6):
            for b in range(6):
                k,m=ni*6+b,nj*6+b
                x=a[i];y=a[j];w=x['wl']
                assert np.array_equal(x['order'][k],y['order'][m])
                # A raw product pair shares a wavelength solution to the precision
                # logged in diagnostics. Large offsets would require interpolation.
                if abs(w-y['wl']).max()>1.e-4:raise ValueError((i,j,'wavelength mismatch',abs(w-y['wl']).max()))
                mask=~(x['bad'][k]|y['bad'][m])&(w>lo)&(w<hi)
                if mask.sum()<nt:continue
                v=x['raw'][k,mask];u=y['raw'][m,mask]
                r=v*u.conj()
                if normalized:
                    sn=(abs(v)/x['err'][k,mask])*(abs(u)/y['err'][m,mask])
                    r=r/np.maximum(1.e-20,abs(r))*np.minimum(sn,2.*np.median(sn))
                if abs(r).sum()<1.e-20:continue
                r=r/abs(r).sum()
                Q=x['F'][k]-y['F'][m]
                offset=x['base'][k]-y['base'][m]
                kw=2.*np.pi/w[mask]
                r=r*np.exp(1j*kw*offset)
                yield (i,j,ni,nj,b,kw,r,Q)
def finddelay(kw,r):
    def quality(d):return abs(np.exp(1j*d*kw)@r)
    v=np.arange(-32.,32.01,.5)
    y=abs(np.exp(1j*np.outer(v,kw))@r)
    q=v[np.argmax(y)]
    j=minimize_scalar(lambda z:-quality(z),bounds=(q-.51,q+.51),method='bounded')
    return j.x,-j.fun,np.angle(np.exp(1j*kw*j.x)@r)
def groups(yr,a,ids=None,lo=2.04,hi=2.41,normalized=True):
    if ids is None:ids=SOURCES[yr]+CAL[yr]
    items=[]
    for i,j in itertools.combinations(ids,2):
        if i<17 and j<17:kind='target'
        elif i>=17:kind='std'
        else:kind='cross'
        for item in cross(a,i,j,lo,hi,normalized):
            _,_,ni,nj,b,k,r,Q=item
            delay,strength,phase=finddelay(k,r)
            items.append(dict(yr=yr,kind=kind,i=i,j=j,ni=ni,nj=nj,b=b,k=k,r=r,Q=Q,delay=delay,
                strength=strength,phase=phase,n=len(r)))
    return items
def solve(tab,part='all',cut=.65):
    v=[r for r in tab if (part=='all' or r['kind']==part) and r['strength']>cut and abs(r['delay'])<27.]
    sl={'all':slice(4),'std':slice(2,4),'target':slice(0,2)}[part]
    A=np.array([r['Q'][sl] for r in v]);d=np.array([r['delay'] for r in v])
    wt=np.array([np.sqrt(r['n']/170.)*r['strength'] for r in v])
    assert np.linalg.matrix_rank(A)==len(A[0])
    f=least_squares(lambda x:(A@x-d)*wt,np.zeros(A.shape[1]),loss='soft_l1',f_scale=.24)
    return f.x,dict(n=len(v),mad=np.median(abs(d-A@f.x)),rms=np.std(d-A@f.x),cond=np.linalg.cond(A))
if __name__=='__main__' and len(sys.argv)==1:
    for y in [0,1]:
        a=get(y)
        tab=groups(y,a)
        for kind in ['target','std','all']:
            p,v=solve(tab,kind)
            print(y,kind,p.round(3),v)
        for i,j in itertools.combinations(a,2):
            r=[x for x in tab if x['i']==i and x['j']==j]
            if r: print(i,j,len(r),np.round(np.median([v['strength'] for v in r]),2),np.round([v['delay'] for v in r[:6]],1))
