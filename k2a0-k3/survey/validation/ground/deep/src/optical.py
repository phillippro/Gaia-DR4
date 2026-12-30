"""Optical check with a synthetic PHOENIX template. Approximate heliocentric velocities in km/s."""
from decompose import *
from astropy.time import Time
def air2vac(x):
 s=(10000./x)**2
 return x*(1+.00008336624212083+.02408926869968/(130.1065924522-s)+.0001599740894897/(38.92568793293-s))
def high(x,f):
 dv=np.median(np.diff(x))
 smooth=gaussian_filter1d(median_filter(np.nan_to_num(f),max(3,int(50/dv))),300./dv)
 return f/np.maximum(smooth,1.e-9)-1
a=fits.getdata(spectrum_path('wave.fits'));m=(a>4800)&(a<7100)
x=C*np.log(a[m]);y=fits.getdata(spectrum_path('phoenix.fits'))[m].astype(float)
t=C*np.log(4802)+np.arange(int(C*np.log(7090/4802)/2))*2
T=CubicSpline(t,high(t,np.interp(t,x,y)))
u=np.arange(-165,195,5.)
rows=[];curves=[]
for filename in ['MRS.fits','857005105.fits.gz','883505105.fits.gz','884805105.fits.gz','uves.fits']:
 hd=fits.open(spectrum_path(filename));h=hd[0].header
 assert abs(h['RA']-63.36343)<.001 and abs(h['DEC']-28.27352)<.001
 uv=filename=='uves.fits'
 if uv:
    mjd=(h['MJD-OBS']+h['MJD-END'])/2
    assert h['SPECSYS']=='TOPOCENT' and hd[1].header['TUCD1']=='em.wl;obs.atmos'
 else:
    mjd=Time(h['DATE-OBS']).mjd
    assert h['HELIO']
 obs=[]
 for j in [1,2]:
    d=hd[1 if uv else j].data[0]
    if uv:
        w,f,se=[d[i].astype(float) for i in range(3)]
        w=air2vac(w)*np.exp(h['ESO QC VRAD HELICOR']/C)
        good=(se>0)&(f>8*se)
    else:
        f,iv,w,am,om=[d[i].astype(float) for i in range(5)]
        good=(iv>0)&(om==0)&(f*np.sqrt(abs(iv))>12)
    use=(w>4960)&(w<5350) if j==1 else (w>6340)&(w<6800)&(abs(w-6564)>19)&(abs(w-6710)>4)
    x=C*np.log(w);y=high(x,f)
    sel=good&use&np.isfinite(y)&(abs(y)<.65)
    U=T(x[sel,None]-u[None,:])
    z=y[sel]-y[sel].mean()
    U-=U.mean(0)
    obs.append((U/np.linalg.norm(z),z/np.linalg.norm(z)))
 for band,take in [('blue',[0]),('red',[1]),('both',[0,1])]:
    if any(len(obs[j][1])<500 for j in take):continue
    X=np.vstack([obs[j][0] for j in take]);z=np.concatenate([obs[j][1] for j in take])
    cc=X.T@z/np.linalg.norm(z)/np.linalg.norm(X,axis=0)
    curves.extend(dict(mjd=mjd,band=band,v=v,cc=co) for v,co in zip(u,cc))
    S=X.T@X;L=np.linalg.cholesky(S+np.eye(len(u))*1.e-9)
    Z=np.linalg.solve(L,X.T@z)
    n,b=np.hypot([7.,12.],C/(2.355*(51690 if uv else 7500)))
    def fun(p):
        v,mid,sep,a,r=p
        return L.T@kernel(u,np.array([v,n,a,mid-sep/2,b,r*a,mid+sep/2,b,r*a]))-Z
    sols=[]
    for V in [0.,30.]:
        for D in [10.,68.,139.]:
            sols.append(least_squares(fun,[V,32.-V,D,.4,.3],bounds=([-45,-55,0,.01,.06],[75,80,190,2.,.85]),max_nfev=60))
    r=min(sols,key=lambda a:a.cost)
    c,mid,sep,depth,ratio=r.x
    a=least_squares(lambda p:L.T@kernel(u,p)-Z,[c,20.,.8],bounds=([-110,4.,.001],[140,60.,2.]))
    loss=lambda l:z@z-Z@Z+2*l.cost
    peaks=find_peaks(cc,prominence=.017,distance=6)[0];peaks=peaks[np.argsort(-cc[peaks])[:4]]
    rows.append(dict(file=filename,mjd=mjd,band=band,n=len(z),v_central=c,v_mid=mid,split=sep,v_left=mid-sep/2,v_right=mid+sep/2,ratio=ratio,improve_vs_one=100*(1-loss(r)/loss(a)),peaks=str(u[peaks].tolist()),ccmax=cc.max()))
    print(filename,band,len(z),np.round(r.x,1),u[peaks],round(cc.max(),3),round(rows[-1]['improve_vs_one'],1),flush=True)
pd.DataFrame(rows).to_csv('results/optical.csv',index=False)
pd.DataFrame(curves).to_csv('results/optical_ccf.csv',index=False)
