"""Diagnostic cross-extractions of CD−35 2722 B.
Use the full local 3x3 measurement covariance plus the same calibration
terms as the primary extraction. Cross-fold inference is descriptive.
The primary orbit fits use the simultaneous, globally projected covariance.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag,helmert
D=Path(__file__).resolve().parents[1]
H=D/'spectral'/'profiles';R=D/'results'
def read(path):
    return list(csv.DictReader(open(path)))
def rows(k):
    return [r for f in sorted(H.glob(k+'*.csv')) for r in read(f)]
def save(name,x):
    with open(R/(name+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in x for k in r)))
        w.writeheader()
        w.writerows(x)
def arr(x,k):
    return np.array([float(r[k]) for r in x])
def onehot(t):
    lab,k=np.unique(t,return_inverse=True)
    return np.eye(len(lab))[k]
def reduce(x,which):
    # Only differences within a CV fold's reference system are used.
    # In date CV every segment is centered separately. For season CV
    # the template for each segment changes when the season changes.
    ix=arr(x,'ix').astype(int);seg=arr(x,'h').astype(int);se=arr(x,'se')
    t=np.unique(ix);f=arr(x,'season').astype(int) if which=='season' else np.zeros(len(x),int)
    assert len(t)>=2
    group=np.array([f[ix==i][0] for i in t])
    y=np.array([[float(r[s]) for s in ('vel','even','odd')] for r in x])
    B=np.array([[[float(r['c%d%d'%(i,j)]) for j in range(3)] for i in range(3)] for r in x])
    # The k=1 extraction has the same known calibration uncertainty but
    # uses the conditional shift variance. A descriptive comparison only.
    C=np.diag((.55*se)**2)
    for sd,idx in [(.060,3*ix+seg%3),(.045,7*ix+seg//3)]:
        Z=sd*onehot(idx)
        C+=Z@Z.T
    Q=np.hstack([np.eye(len(t))[:,group==k]@helmert(np.sum(group==k)).T for k in np.unique(f)])
    X=np.column_stack([onehot(ix)@Q,onehot(seg+f*100)])
    assert np.linalg.matrix_rank(X)==X.shape[1]
    def run(A,b,E):
        n=E.shape[1];L=np.kron(X,np.eye(n))
        W=np.linalg.solve(A,L).T;N=W@L;score=W@b.ravel()
        P=np.kron(Q,np.eye(n))
        u=P@np.linalg.solve(N,score)[:P.shape[1]]
        return u.reshape(-1,n)
    Z=block_diag(*B)
    Z[::3,::3]+=C
    est=run(Z,y,y)
    v0=run(C+np.diag(arr(x,'variance')),arr(x,'v0'),y[:,:1])
    # Nonlinear shifts are a sensitivity diagnostic. Fill unavailable
    # measurements with the linear value only for this separate diagnostic.
    nonlinear=np.array([[float(r['nl'+s]) for s in ('vel','even','odd')] for r in x])
    valid=np.isfinite(nonlinear).all(axis=1)
    nonlinear[~valid]=y[~valid]
    z=run(Z,nonlinear,nonlinear)
    return t,np.column_stack([v0,est]),z,sum(valid)
def centered(z,g):
    y=z.copy()
    for k in np.unique(g):
        y[g==k]-=np.mean(y[g==k],axis=0)
    return y
def corr(s,t):
    return np.corrcoef(s,t)[0,1]
def summary():
    x=rows('cross_');c=rows('inject_');train=rows('training_')
    assert len(x)==1592 and len(train)==668 and len(c)==969
    assert all(r['status']=='ok' for r in x+train)
    tmp=[]
    for sig in ['velocity','even','odd']:
        q=[r for r in c if r['signal']==sig]
        for feature in ('standard','vel','even','odd'):
            a=arr(q,feature);qt=np.percentile(a,[5,16,50,84,95])
            tmp.append(dict(injected=sig,readout=feature,n=len(q),amp=q[0]['amplitude'],
                           **dict(zip(['p05','p16','median','p84','p95'],qt))))
    save('cd_profile_transfer',tmp)
    ref=np.load(H/'fit_d50_s075.npz');T=ref['T']
    shapes=(ref['v'].reshape(3,-1)@ref['Q']).T;standard=np.load(H/'fit_standard.npz')['vel']/1.e3
    benchmark=np.column_stack([standard,shapes])
    info=read(D/'spectral'/'epochs.csv');tests=[];night=[];splits=[];segrows=[]
    for cut,which,d in [(.9,'date',5.),(.9,'season',5.),(.97,'date',5.),(.9,'date',3.5),(.9,'season',3.5)]:
        b=[r for r in x if r['which']==which and float(r['cut'])==cut and float(r['d'])==d]
        base=dict(cut=cut,fold=which,d=d)
        reg={}
        bands=dict(all=lambda h:True,long=lambda h:h<9,short=lambda h:h>=9,
                   odd_order=lambda h:h//3%2,even_order=lambda h:h//3%2==0,
                   det1=lambda h:h%3==0,det2=lambda h:h%3==1,det3=lambda h:h%3==2)
        for band,ok in bands.items():
            p=[r for r in b if ok(int(r['h']))]
            if len(p)<24:continue
            t,a,z,valid=reduce(p,which)
            reg[band]=(t,a)
            g=np.array([int(info[v]['season']) if which=='season' else 0 for v in t])
            m=centered(benchmark[np.searchsorted(T,t)],g)
            assert max(np.abs(centered(a,g)-a).ravel())<1.e-8
            tests.append(dict(**base,band=band,n_seg=len(set(r['h'] for r in p)),n_pairs=len(p),n=len(t),n_nonlinear=valid,
                 r_standard=corr(a[:,0],m[:,0]),r_velocity=corr(a[:,1],m[:,1]),r_odd=corr(a[:,3],m[:,3]),
                 r_standard_odd=corr(a[:,0],a[:,3]),r_standard_even=corr(a[:,0],a[:,2]),
                 r_standard_nlodd=corr(a[:,0],z[:,2]),std_v0=np.std(a[:,0])*1000,
                 std_v=np.std(a[:,1])*1000,std_even=np.std(a[:,2])*1000,std_odd=np.std(a[:,3])*1000,
                 d_vel=np.std(a[:,1]-a[:,0])*1000,d_nl=np.std(z[:,0]-a[:,1])*1000,
                 d_nlodd=np.std(z[:,2]-a[:,3])*1000))
            for i,k in enumerate(t):
                night.append(dict(**base,band=band,ix=k,date=info[k]['date'],standard=a[i,0],
                                  vel=a[i,1],even=a[i,2],odd=a[i,3],nlvel=z[i,0],nleven=z[i,1],nlodd=z[i,2]))
        for b1,b2 in [('long','short'),('even_order','odd_order'),('det1','det2'),('det2','det3'),('det1','det3')]:
            if b1 not in reg or b2 not in reg:continue
            i,a=reg[b1];j,v=reg[b2];common,ii,jj=np.intersect1d(i,j,return_indices=True)
            for k in ['global','within']:
                g=np.array([int(info[l]['season']) if k=='within' or which=='season' else 0 for l in common])
                p,q=centered(a[ii],g),centered(v[jj],g)
                for h1,h2,u,w in [(b1,b2,p,q),(b2,b1,q,p)]:
                    s,o=u[:,0],w[:,3]
                    leave=[corr(np.delete(s,k),np.delete(o,k)) for k in range(len(s))]
                    splits.append(dict(**base,rv=h1,profile=h2,centering=k,n=len(s),
                        r_velocity_odd=corr(s,o),r_velocity_even=corr(s,w[:,2]),r_odd=corr(u[:,3],o),
                        min_leave=min(leave),max_leave=max(leave),slope=(s@o)/(o@o)))
        for h in sorted(set(int(r['h']) for r in b)):
            u=[r for r in b if int(r['h'])==h]
            ii=arr(u,'ix').astype(int);g=arr(u,'season') if which=='season' else np.zeros(len(ii))
            s=centered(arr(u,'odd'),g);v=centered(benchmark[np.searchsorted(T,ii)],g)
            segrows.append(dict(**base,h=h,n=len(s),r_odd=corr(s,v[:,3]),r_v0odd=corr(s,v[:,0]),
                gain=(s@v[:,3])/(v[:,3]@v[:,3]),std_odd=s.std()))
    for key,values in [('cross',tests),('splits',splits),('segments',segrows),('night',night)]:
        save('cd_profile_'+key,values)
if __name__=='__main__':summary()
