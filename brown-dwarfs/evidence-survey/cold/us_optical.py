"""Check USco 1610 A in a separate, high-S/N VLT/GIRAFFE spectrum.

Prepare locally, using the native 1D spectra and their reference frames.
Fit on the cluster. Do not attach formal uncertainties to template mismatch.
"""
from select_list import *
import numpy as np,hashlib,sys,os
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
SRC=D/'surveys';T=P/'rvs_control'
C=299792.458
def prepare():
    from astropy.io import fits
    meta={r['adp_dpid']:r for r in rd(SRC/'hcatW.csv')}
    out=[];arr={}
    for i,f in enumerate(['gir34']+[f'specRef{x}'for x in range(4)]):
        p=SRC/(f+'.fits')
        with fits.open(p)as h:
            assert len(h)==2
            for a in h:
                assert a.verify_checksum()!=0 and a.verify_datasum()==1
            r=h[0].header;v=h[1].header
            assert v['TUCD1']=='em.wl;obs.atmos'
            z=h[1].data[0]
            w,y,e=[np.asarray(z[j],dtype=float)for j in range(3)]
            k=r['ARCFILE'].replace('.fits','')
            if i==0:
                assert v['TUNIT1']=='nm'and r['SPECSYS']=='HELIOCEN'and k=='ADP.2019-05-16T08:45:36.185'
                assert abs(r['RA']-242.633086425)<.0002 and abs(r['DEC']+19.21847067)<.0002
                vel=0.
                bc=r['BARYCORR'];hc=r['HELICORR']
                w=w*(1.+bc/C)/(1.+hc/C)
                R=float(r['SPEC_RES'])
            else:
                a=meta[k];assert v['TUNIT1']=='Angstrom'and r['SPECSYS']=='BARYCENT'
                assert abs(r['MJD-OBS']-float(a['mjd_obs']))<1.e-5
                assert abs(r['ESO DRS BJD']-float(a['drs_bjd']))<1.e-5
                w=w/10.;vel=float(a['drs_ccf_rvc'])
                bc=r['ESO DRS BERV'];hc=''
                R=115000.
            J=(w>659.)&(w<691.1)&np.isfinite(y+w)
            assert np.all(np.diff(w[J])>0.)
            arr[f]=np.vstack((w[J],y[J],e[J],np.full(J.sum(),vel),np.full(J.sum(),bc),np.full(J.sum(),R)))
            out.append(dict(label=f,archive=k,file=p.name,url='https://dataportal.eso.org/dataPortal/file/'+k,bytes=p.stat().st_size,
                        sha256=hashlib.sha256(p.read_bytes()).hexdigest(),date=r['DATE-OBS'],star=r['OBJECT'],
                        RV=vel,BERV=bc,HELI=hc,res=R,n=J.sum(),wave=v['TUCD1'],frm=r['SPECSYS']))
    save(T/'optrefs.csv',out)
    np.savez_compressed(T/'optical.npz',**arr)
    print(*[(a['star'],a['n'])for a in out])
def hermite(w,y,width):
    z=gaussian_filter1d(y,width/np.median(np.diff(w)))
    return y/z-1.
def kernel(vs,dv):
    if vs==0:return np.ones(1)
    l=1+int(np.ceil(vs/dv))
    u=(np.arange(-l,l+1)[:,None]+(np.arange(32)+.5)/32.-.5)*dv/vs
    g=np.maximum(0.,1.-u*u)
    y=(.8*np.sqrt(g)+.3*np.pi*g).sum(1)
    return y/np.sum(y)
def fit(ref):
    with np.load(T/'optical.npz')as f:
        w,y,e,_,bc,R=f['gir34'];W,Y,E,V,B,S=f[ref]
    wave=np.exp(np.linspace(np.log(W[0]),np.log(W[-1]),len(W)))
    d=C*np.log(wave[1]/wave[0])
    A=np.interp(wave,W,Y);s=C/2.35482*np.sqrt(R[0]**-2-S[0]**-2)
    Z=gaussian_filter1d(A,s/d)
    clean=(w>660.2)&(w<684.5)&(abs(w-670.78)>.245)
    air=(w>686.3)&(w<690.3)
    rows=[]
    for hp in [.16,.33,.75]:
        target=hermite(w,y,hp)
        for mode in ['star','atmosphere']:
            m=clean if mode=='star'else air
            vref=V[0] if mode=='star'else B[0]
            centers=np.linspace(660.2,684.5,10)if mode=='star'else np.linspace(686.3,690.3,4)
            zero=0. if mode=='star'else bc[0]
            vs=zero+np.linspace(-60.,60.,601)
            def quad(t):
                imax=np.argmax(t)
                if imax==0 or imax==len(t)-1:return vs[imax]
                a,b,c=t[imax-1:imax+2]
                return vs[imax]+.1*(a-c)/(a+c-2*b)
            for rot in ([0.,5.,8.,11.,14.,17.,20.,23.,26.,29.,32.,38.]if mode=='star'else [0.]):
                z=np.convolve(Z,kernel(rot,d),'same')
                Y0=hermite(wave,z,hp)
                fun=CubicSpline(wave,Y0)
                pix=m&(w*(1.+vref/C)/(1.+vs.min()/C)<wave[-1]-.13)&(w*(1.+vref/C)/(1.+vs.max()/C)>wave[0]+.13)
                scores=[];norm=[];vars0=[];peak=[];nused=[]
                for u,a in zip(centers[:-1],centers[1:]):
                    I=pix&(w>=u)&(w<a)
                    x=w[I];fy=target[I]
                    assert I.sum()>150
                    t=fun(x[None,:]*(1.+vref/C)/(1.+vs[:,None]/C))
                    Q=np.linalg.qr(np.stack((x-x.mean(),np.ones(len(x)))).T)[0]
                    fy=fy-Q@(Q.T@fy);t-=t@Q@Q.T
                    T0=np.einsum('ij,ij->i',t,t)
                    prod=t@fy
                    sc=np.maximum(prod,0.)**2/T0
                    scores.append(sc);norm.append(prod/T0);vars0.append(fy@fy);nused.append(I.sum());peak.append(quad(sc))
                g=np.stack(scores);v=g.sum(0);p=v.argmax();j=np.asarray([quad(v-row) for row in g])
                rms=np.sqrt((sum(vars0)-v[p])/sum(nused))
                rows.append(dict(ref=ref,mask=mode,hp=hp,rot=rot,v=quad(v),dv=quad(v)-zero,explain=v[p]/sum(vars0),rms=rms,
                         leaveMin=j.min(),leaveMax=j.max(),jk=np.std(j)*np.sqrt(len(j)-1),rangeMin=min(peak),rangeMax=max(peak),
                         beta=np.median(np.array(norm)[:,p]),peaks=' '.join('%.3f'%b for b in peak)))
    save(T/f'opt_{ref}.csv',rows)
    for k in ['star','atmosphere']:print(max([b for b in rows if b['mask']==k and b['hp']==.33],key=lambda b:b['explain']),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='prep':prepare()
    else:fit('specRef'+os.getenv('SLURM_ARRAY_TASK_ID','0'))
