"""Independent test for common asymmetry in the stationary telluric lines.
Only these line-shape diagnostics re-open masked pixels in the supplied
first-pass arrays. The interstellar Doppler analysis remains identical.
"""
import sys,csv
import numpy as np
from pathlib import Path
from scipy.ndimage import gaussian_filter1d
from scipy.linalg import block_diag,helmert
D=Path(__file__).resolve().parent
H=D/'profiles'
W=D.parent.parent/'companion-data'
C=299792.458
def read(p):return list(csv.DictReader(open(p)))
def save(p,x):
    with open(p,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in x for k in r)))
        w.writeheader();w.writerows(x)
def capture():
    import os,hashlib
    sys.path.insert(0,str(W))
    import atmosphere as atm
    assert hashlib.sha256((W/'atmosphere.py').read_bytes()).hexdigest() in (W/'MANIFEST.sha256').read_text()
    os.chdir(W);s=atm.Sky()
    pack={};z=np.load(W/'input'/'crires_blocks.npz');data=[z[k] for k in ['flux','err','mask']]
    # The first-pass pixel package contains the original flux and error,
    # but its validity bit incorporates the masks on terrestrial lines.
    # Recover the original masks by verifying every one against the IDPs.
    for a in read(D/'basis_manifest.csv'):
        h=int(a['h']);q=np.load(D/'basis'/('pixels_%02d.npz'%h));d=q['data']
        mask=[]
        for i,m in enumerate(q['ix']):
            y,e,v,_=atm.pixels(*[x[m,h].astype(float) for x in data])
            np.testing.assert_allclose(y,d[i,0],rtol=.00001,atol=.000001)
            np.testing.assert_allclose(e,d[i,1],rtol=.00001,atol=.000001)
            mask.append(v)
        pack['h%02d'%h]=np.packbits(np.array(mask),axis=-1)
    path=H/'earth_inputs.npz'
    np.savez_compressed(path,grid=s.a,**pack)
    src=[W/'atmosphere.py']+[W/'raw'/('sky_'+x+'.fits') for x in ['dry','wet']]+[W/'input'/'crires_blocks.npz',path]
    save(H/'stationary_manifest.csv',[dict(file=x.name,bytes=x.stat().st_size,sha=hashlib.sha256(x.read_bytes()).hexdigest()) for x in src])
    print(path,path.stat().st_size)
if __name__=='__main__' and sys.argv[1]=='capture':
    capture();sys.exit()

def model(q,u,v,scale,step):
    y=np.exp(-q[:,1]*u-q[:,2]*v)
    t=np.column_stack((y,-q[:,1:]*y[:,None]))
    z=gaussian_filter1d(t,scale/step,axis=0,mode='nearest',truncate=3.5)
    dv=np.gradient(z[:,0],step)
    return np.column_stack((z,-dv,np.gradient(dv,step)*scale))
def run(inputs,h,step,cal):
    t=inputs['grid']
    z=np.load(D/'basis'/('pixels_%02d.npz'%h))
    x=z['x'].astype(float);wl=z['wl']
    lam=z['wl']*np.exp(x/C)
    ok=np.unpackbits(inputs['h%02d'%h],axis=-1).astype(bool)
    data=z['data'].astype(float)
    bs=[];err=[]
    for i,k in enumerate(z['ix']):
        c=cal[h,k]
        p=[float(c[n]) for n in ('dry','scale_water','width')]
        xw=x[i]
        # Reproduce the same SkyCalc grid at the calibrated wavelengths.
        delta=52.0
        a=t[(t[:,0]>lam[i,0]*(1.-delta/C))&(t[:,0]<lam[i,-1]*(1.+delta/C))]
        grid=C*np.log(a[:,0]/wl)
        m=model(a,*p,step)
        raw=lambda d:np.interp(xw+d,grid,m[:,0])
        transfer=np.column_stack([np.interp(xw,grid,w) for w in m.T])
        r,e,keep,tr,dv=data[i]
        err.append(max(abs(transfer[:,0]-tr)))
        disp=np.linspace(-1,1,len(r))
        ref=transfer[:,3]
        A=np.column_stack([ref,ref*disp,ref*(2.*disp**2-1.),transfer[:,[1,2,4]],tr,tr*disp,tr*disp**2])
        start=r-transfer[:,0]
        for d in [1.25,2.,3.5,5.]:
            even=(raw(-d)+raw(d)-2.*raw(0))/(2.*d)
            odd=(raw(-d)-raw(d))/(2.*d)-(raw(-2.*d)-raw(2.*d))/(4.*d)
            for hp in [2.1,5.,11.]:
                # Remove broad stellar features. The same linear filter
                # acts on data, residuals, every design vector and injection.
                H0=np.column_stack([start,A,even,odd])
                H0[~ok[i]]=0.
                J=(H0-gaussian_filter1d(H0,hp,axis=0,mode='nearest',truncate=3.5))
                mask=ok[i]&(e>0)
                J=J[mask]
                w=(e[mask]**2+.068**2)**-1
                w/=1.+w*J[:,0]**2/3.5**2
                Z=J[:,1:];P=(Z.T*w)@Z;u=Z.T@(w*J[:,0])
                # Atmospheric and continuum priors are regularizers.
                # Zero point, odd and even deformations have none.
                sd=np.array([1.e6,1.,.6,.32,5.,.7,.08,.06,.05,1.e6,1.e6])
                P+=np.diag(sd**-2)
                cov=np.linalg.inv(P);fit=cov@u
                old=np.linalg.inv(P[:-2,:-2]);bias=old@P[:-2,-2:]
                assert np.max(abs(fit[:-2]+bias@fit[-2:]-old@u[:-2]))<1.e-5
                # Marginalize a Gaussian width in all models. A high
                # variance for the second difference is acceptable.
                info=dict(h=h,ix=k,d=d,hp=hp,snr=c['snr'],tr=np.sum(mask&(tr<.8)),n=len(J),
                        v0=(old@u[:-2])[0],e0=np.sqrt(old[0,0]),v=fit[0],width=fit[5],
                        even=fit[-2],odd=fit[-1],sd_v=np.sqrt(cov[0,0]),sd_odd=np.sqrt(cov[-1,-1]),
                        sd_even=np.sqrt(cov[-2,-2]),leak_even=bias[0,0],leak_odd=bias[0,1],
                        scale=np.sqrt(np.mean(w*(J[:,0]-Z@fit)**2)))
                bs.append(info)
    print(h,len(err),max(err),flush=True)
    assert max(err)<.0002
    return bs
def get(bb,k):
    return np.array([float(r[k]) for r in bb])
def analyze(bb):
    d=np.load(H/'fit_d50_s075.npz');T=d['T'];T=T.astype(int)
    std=np.load(H/'fit_standard.npz')['vel']/1000.
    ref=np.tile(std,(1,1)).T
    changes=(d['v'].reshape(3,-1)@d['Q']).T
    RV,odd=ref[:,0],changes[:,2]
    Q=helmert(len(T))
    rows=[];tests=[]
    for w in (1.25,2.,3.5,5.):
        for hp in (2.1,5.,11.):
            for tag in ('all','deep','long','short','unused'):
                use=[r for r in bb if r['hp']==hp and r['d']==w and r['sd_odd']<5. and r['e0']<.7 and
                    {'all':True,'deep':r['tr']>=100,'long':r['h']<9,'short':r['h']>=9,'unused':r['h'] in [6,9,15,18]}[tag]]
                if len(use)<40:continue
                i=get(use,'ix').astype(int);h=get(use,'h').astype(int)
                if len(np.unique(i))!=len(T):continue
                G=np.eye(len(T))[np.searchsorted(T,i)]
                X=G@Q.T;B=np.eye(len(np.unique(h)))[np.unique(h,return_inverse=True)[1]]
                Z=np.column_stack([X,B]);y=get(use,'odd')
                P=get(use,'sd_odd')**-2
                N=Z.T*P;A=np.linalg.solve(N@Z,N)[:len(Q)]
                err=Q.T@A@y
                cov=Q.T@np.linalg.inv(N@Z)[:len(Q),:len(Q)]@Q
                gain=np.median(get(use,'leak_odd'))
                spill=Q.T@A@(y*get(use,'leak_odd'))
                # Segment intercepts and all other directions were fitted
                # without restricting the telluric time dependence.
                J=Q@cov@Q.T;C0=np.linalg.inv(J)
                def slope(x):
                    g=Q@x
                    return g@C0@(Q@err)/(g@C0@g),1./np.sqrt(g@C0@g)
                a,b=slope(odd);l,t=slope(RV)
                z=y-Z@np.linalg.solve(N@Z,N@y)
                meta=dict(d=w,hp=hp,part=tag,n=len(use),segments=len(np.unique(h)))
                tests.append(dict(**meta,sd_odd=err.std(),med_unc=np.median(np.sqrt(cov.diagonal())),
                    r_odd=np.corrcoef(odd,err)[0,1],slope_odd=a,unc_odd=b,
                    r_rv=np.corrcoef(RV,err)[0,1],slope_rv=l,unc_rv=t,
                    dispersion=np.sqrt(P@z**2/(len(z)-len(N))),
                    chi2=(Q@err)@C0@(Q@err),leak=gain,std_spill=spill.std(),
                    r_spill=np.corrcoef(spill,RV)[0,1]))
                for j,k in enumerate(T):
                    rows.append(dict(**meta,ix=k,odd=err[j],sd_odd=np.sqrt(cov[j,j]),spill=spill[j]))
    save(H/'earth_summary.csv',tests);save(H/'earth_night.csv',rows)
if __name__=='__main__':
    inputs=np.load(H/'earth_inputs.npz')
    step=np.median(np.diff(np.log(inputs['grid'][:,0])*C))
    cal={(int(i['h']),int(i['source'])):i for i in read(D/'crires_telluric.csv')}
    rows=[]
    for a in read(D/'basis_manifest.csv'):
        rows.extend(run(inputs,int(a['h']),step,cal))
        if sys.argv[1]=='check':break
    if sys.argv[1]!='check':
        save(H/'earth_all.csv',rows);analyze(rows)
