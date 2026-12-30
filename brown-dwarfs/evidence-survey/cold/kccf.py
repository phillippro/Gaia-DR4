"""Blind consistency check of the stellar-template correlations in K.

Remove a smooth continuum, approximate PCA tellurics and changes in the
wavelength response first. Retain a separate correlation for every nod and order.
Use the main quadrature only to localize the signal, not for final uncertainties.
"""
from kmeasure import *
def calibration(pref=''):
    data=rd(N/(pref+'stationary.csv'))
    return {int(r['i']):r for r in rd(N/(pref+'slit.csv'))},{(int(r['i']),int(r['j'])):r for r in data}
def wave(i,j,sl,st,rule='clean'):
    d=sl[i]
    c=float(d['center'])
    y=vacuum(i,j)+c
    r=st.get((i,j))
    if r is None:return y
    q,s,t,w,err,u=[float(r[k])for k in ('shift','sig','sl','curve','slerr','peak')]
    ok=abs(q-c)<max(min(3.*s,2.5),1.0) and u>=2.
    if rule=='raw':return y
    elif rule=='order':return y+q-c+t*U+w*(U*U-1/3.)if ok else y
    if ok:y=y+(q-c)*.38**2/(.38**2+s*s)+.5**2/(err**2+.5**2)*t*U
    return y
def flatten(i,j,f,v,w):
    # This fit does not use a stellar velocity or feed back onto the calibration.
    I=np.isfinite(f+v)&(v>0)&(X>=35)&(X<2012)
    if I.sum()<700:return
    J=trbasis(setting(i)[0])
    u=U[I];y=w[I];g=f[I];var=v[I]
    a=J(y);a1=J(y,1)
    P=np.polynomial.chebyshev.chebvander(u,12)
    tx=np.c_[a[:,0,None]*P,a[:,1:],a1[:,0],a1[:,0]*u,a[:,7]*u,np.ones(len(u)),u]
    med=np.median(g)
    if med<4:return
    wt=1./(np.maximum(var,np.median(var)*.5)+(.055*med)**2)
    W=wt.copy()
    for step in range(4):
        Q=tx.T*W
        V=np.linalg.solve(Q@tx+np.eye(tx.shape[1])*.004/med**2,Q@g)
        m=tx@V
        W=wt/(1.+wt*(m-g)**2/16.)
    p=np.median((g-m)**2*wt)/.455
    W/=max(p,1.)
    I0=(m>med*.26)&(a[:,0]>.48)&(m<med*3.)
    b=float(M[i]['bary'])
    return y[I0]+b,(m*W*(g-m))[I0],(W*m**2)[I0]
def deposits(y,score,info,l,r):
    # A two-point interpolation of velocity sums is sufficient for localization.
    v=np.clip(y-l,0.,r-l-2.);k=v.astype(int);u=v-k
    S=[]
    for a in [score,info]:
        S.append(np.bincount(k,weights=a*(1.-u),minlength=r-l)+np.bincount(k+1,weights=a*u,minlength=r-l))
    return S
def evaluate(pref=''):
    sl,st=calibration(pref)
    data={};rows=[]
    for i in sorted(sl):
        if 70<=i<76:continue
        # Keep the hot standards as an independent absence-of-stellar-lines check.
        if 56<=i<70 and float(M[i]['snr'])<20.:continue
        f,v=get(i)
        for j in range(9):
            w=wave(i,j,sl,st)
            z=flatten(i,j,f[j],v[j],w)
            if z is None:continue
            y,s,v0=z
            a0=C*np.log(762500./(39-j)/22000.)
            lo=int(a0-4250);hi=lo+9000
            data[i,j]=deposits(y,s,v0,lo,hi)
            rows.append(dict(i=i,j=j,lo=lo,name=name(i),setup=setting(i),npix=len(y)))
        print(i,flush=True)
    save(N/(pref+'bins.csv'),rows)
    np.savez_compressed(N/(pref+'bin.npz'),T=np.stack([data[r['i'],r['j']]for r in rows]).astype('f4'))
def search(air=False):
    rows=rd(N/'bins.csv');data=np.load(N/'bin.npz')['T'].astype(float)
    dv=200;V=np.arange(-dv,dv+1)
    scores=[];info=[];meta=[]
    for t in (3300,2200,1800):
        for vel in (3.,12.,24.,45.,65.):
            S=np.zeros((len(data),len(V)));Q=S.copy()
            for j in range(9):
                for mode in ('N','M','S'):
                    idx=np.array([b for b,r in enumerate(rows)if r['setup'][0]==mode and int(r['j'])==j])
                    if not len(idx):continue
                    l=int(rows[idx[0]]['lo'])
                    am=model(t,vel,3.65 if mode=='N'else 4.9,air)
                    f=am(np.arange(l-dv,l+data.shape[2]+dv))
                    for k in idx:
                        S[k]=correlate(f,data[k,0],mode='valid',method='fft')[::-1]
                        Q[k]=correlate(f*f,data[k,1],mode='valid',method='fft')[::-1]
            scores.append(S);info.append(Q)
            meta.append([t,vel])
            for target,ep in [('w12A','N'),('w12A','M'),('w12B','N'),('w12B','M'),('w04B','S'),('standard','M')]:
                if (target=='w12A')!=(t==3300):continue
                ix=[k for k,r in enumerate(rows) if r['name']==target and int(r['j']) in [5,6,7,8] and r['setup'][0]==ep]
                f=S[ix].sum(0)/np.sqrt(Q[ix].sum(0).clip(1.e-9))
                print(t,vel,target,ep,V[f.argmax()],round(max(f),2),round(f.std(),2),flush=True)
    np.savez_compressed(N/('broad_air.npz' if air else 'broad.npz'),meta=meta,v=V,S=np.stack(scores).astype('f4'),Q=np.stack(info).astype('f4'))
if __name__=='__main__':
    if sys.argv[1]=='make':evaluate()
    if sys.argv[1]=='comparison':evaluate('com_')
    else:search(sys.argv[1]=='air')
