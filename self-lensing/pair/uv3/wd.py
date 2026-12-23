"""Conditional UV checks from Montreal absolute GALEX magnitudes and SVO throughput curves."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.interpolate import interp1d
from sed import bands,band_flux
from scipy.constants import c,k,h,parsec
from extinction import ccm89
RE=6.3781e6
GM=1.3271244e20
def tables():
    for path in sorted(Path('raw').glob('Table_Mass*')):
        mass=float(path.name.split('_')[-1])
        lines=path.read_text().splitlines()
        for j,line in enumerate(lines):
            if 'grid' not in line: continue
            atmo='H' if 'hydrogen' in line else 'He'
            size=int(line.split()[0])
            g=np.array([v.split() for v in lines[j+2:j+2+size]],float)
            interp=interp1d(g[:,0],g[:,[1,37,40,41]].T,axis=-1)
            yield mass,atmo,interp
def bb(t,r_m,d_pc,ebv):
    wave=np.arange(120.,1100.1,.5)
    lm=wave/1e9
    flux=2*np.pi*h*c**2/lm**5/np.expm1(h*c/(lm*k*t))*1e-9*(r_m/(d_pc*parsec))**2
    flux*=10**(-.4*ccm89(wave*10,3.1*ebv,3.1))
    return np.array([band_flux(b,wave,flux)*1e6 for b in ('GALEX.FUV','GALEX.NUV','TESS.Red')])
def main():
    st=pd.read_csv('sed_summary.csv')
    st=st.loc[st.metal=='ckp00'].set_index('tic')
    a,b=st.loc[52869343],st.loc[63082902]
    obs=pd.read_csv('63082902_galex_match.csv')
    obs=obs[(obs.sep_arcsec<2)&(obs.fuv_mag>0)]
    results=[]
    pred=[]
    T=np.arange(6500,30001,10)
    for mass,atmo,f in tables():
        if mass>=1.15:
            t=np.array([8000,10000,12000,15000,20000,30000,40000,50000])
            t=t[t<=f.x[-1]]
            glog,G,F,N=f(t)
            rad=np.sqrt(GM*mass*100*10**(-glog))/RE
            for x,r,g,fu,nu in zip(t,rad,G,F,N):
                dm=5*np.log10(a.d_pc/10)
                pred.append(dict(mass=mass,atmo=atmo,temp=x,r_earth=r,
                    G_ratio_to_total=10**(-.4*(g+dm+.2334-13.08023)),
                    FUV_mag=fu+dm+8.06*a.ebv,NUV_mag=nu+dm+7.95*a.ebv,
                    FUV_uJy=3631e6*10**(-.4*(fu+dm+8.06*a.ebv)),
                    NUV_uJy=3631e6*10**(-.4*(nu+dm+7.95*a.ebv))))
        if not (1.00<=mass<=1.15):continue
        glog,G,F,N=f(T)
        rad=np.sqrt(GM*mass*100*10**(-glog))/RE
        dm=5*np.log10(b.d_pc/10)
        for ebv in [0,.03,.054]:
            model=3631e6*10**(-.4*(np.array([F+8.06*ebv,N+7.95*ebv])+dm))
            for row in obs.itertuples():
                # Empirical systematic uncertainty floor, not an inference over atmosphere models.
                true=np.array([row.fuv_flux-b.FUV_uJy,row.nuv_flux-b.NUV_uJy])
                err=np.hypot(np.array([row.fuv_fluxerr,row.nuv_fluxerr]),.05*true)
                chi2=np.sum(((true[:,None]-model)/err[:,None])**2,axis=0)
                ix=chi2.argmin()
                scale=np.sum(true[:,None]*model/err[:,None]**2,axis=0)/np.sum((model/err[:,None])**2,axis=0)
                chi2scaled=np.sum(((true[:,None]-scale*model)/err[:,None])**2,axis=0)
                u=chi2scaled.argmin()
                results.append(dict(field=row.field,mjd=row.mjd,aflag=row.fuv_artifact+row.nuv_artifact,
                    mass=mass,atmo=atmo,ebv=ebv,T_fixed=T[ix],r_fixed=rad[ix],fixed_chi2=chi2[ix],
                    fuv_fixed_uJy=model[0,ix],nuv_fixed_uJy=model[1,ix],
                    T_color=T[u],r_color_earth=rad[u]*scale[u]**.5,r_scale=scale[u]**.5))
    pd.DataFrame(pred).to_csv('52869343_wd_predictions.csv',index=False)
    out=pd.DataFrame(results)
    out.to_csv('63082902_wd_uv.csv',index=False)
    print(out[(out.mass==1.1)&(out.ebv==.03)].to_string(index=False))
    tests=[]
    for kind,T,R in [('NS',1e6,12000),('NS',2e6,15000),('WD',10900,1.54*RE),('WD',8429,1.30*RE)]:
        fu,nu,te=bb(T,R,b.d_pc,.03)
        tests.append(dict(kind=kind,temperature=T,radius_km=R/1000,ebv=.03,FUV_uJy=fu,NUV_uJy=nu,
                          TESS_uJy=te,eclipse_ppm=1e6*te/(1e6*b.TESS_Jy+te)))
    out=pd.DataFrame(tests)
    out.to_csv('63082902_blackbody.csv',index=False)
    print(out.to_string(index=False))
if __name__=='__main__':main()
