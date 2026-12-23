"""Approximate TESS absolute flux density via interpolated Montreal WD magnitudes."""
import numpy as np,pandas as pd
from pathlib import Path
from extinction import ccm89
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from wd import RE,GM
from sed import C,bands
RS=6.957e8

def load(mass,atmo='H'):
    path=Path('raw/Table_Mass_'+mass)
    lines=path.read_text().splitlines()
    i=next(j for j,s in enumerate(lines) if ('hydrogen' if atmo=='H' else 'helium') in s)
    return np.array([s.split() for s in lines[i+2:i+2+int(lines[i].split()[0])]],float)
def model(mass,atmo,dist,ebv,system='ps1'):
    d=load(mass,atmo)
    # Optical absolute magnitudes on the AB scale, 2MASS J on Vega scale.
    if system=='ps1':
        lam=np.array([481.,617.,752.,866.,962.,1235.])
        idx=[29,30,31,32,33,9]
    elif system=='sdss':
        lam=np.array([469.,617.,748.,893.,1235.])
        idx=[25,26,27,28,9]
    f=3631*10**(-.4*d[:,idx])
    f[:,-1]*=1594/3631
    w,s,_=bands['TESS.Red']
    fnu=np.exp(PchipInterpolator(np.log(lam),np.log(f),axis=-1)(np.log(w)))
    model=np.trapezoid(fnu*1e-26*C/w**2*s*10**(-.4*ccm89(w*10,3.1*ebv,3.1)),w,axis=-1)*(10/dist)**2
    radius=np.sqrt(GM*float(mass)*100*10**(-d[:,1]))/RE
    return PchipInterpolator(d[:,0],model),PchipInterpolator(d[:,0],radius)
def result(t,r,flux,radius,primary):
    sec=flux(t)*(r/radius(t))**2
    return 1e6*sec/(primary+sec)
def main():
    rows=[]
    sd=pd.read_csv('sed_summary.csv')
    for system in ['ps1','sdss']:
      for m in ['1.15','1.20','1.25','1.30','1.334']:
        for atmo in (['H'] if m=='1.334' else ['H','He']):
          for ebv in [.06,.09843,.13]:
            flux,radius=model(m,atmo,422,ebv,system)
            for rad in [.0049,None]:
                r=lambda t:rad*RS/RE if rad else radius(t)
                pred=lambda t:result(t,r(t),flux,radius,.0249)
                T=brentq(lambda t:pred(t)-511,5000,flux.x[-1]) if pred(flux.x[-1])>511 else np.nan
                rows.append(dict(mass=m,atmo=atmo,system=system,ebv=ebv,mode='fixed' if rad else 'grid',
                         r_sun=r(T)*RE/RS,T_lim=T,ppm_10000=pred(10000),ppm_15000=pred(15000),ppm_20000=pred(20000),ppm_30000=pred(30000)))
    d=pd.DataFrame(rows)
    print(d[(d.ebv==.09843)&(d.mass=='1.25')].to_string(index=False))
    d.to_csv('52869343_occultation.csv',index=False)
    rows=[]
    uv=pd.read_csv('63082902_wd_uv.csv')
    primary=sd[(sd.tic==63082902)&(sd.metal=='ckp00')].TESS_Jy.iloc[0]
    for system in ['ps1','sdss']:
        for row in uv[(uv.aflag==0)&(uv.mass==1.10)&(uv.atmo=='H')].itertuples():
            flux,radius=model('1.10','H',138.16,row.ebv,system)
            for label,T,r in [('UVnorm',row.T_color,row.r_color_earth),('UVfixed',row.T_fixed,row.r_fixed),('MotherwaySED',10900,1.54),('MotherwayEclipse',8429,1.30)]:
                pred=lambda R:result(T,R,flux,radius,primary)
                rinv=lambda depth:brentq(lambda R:pred(R)-depth,.01,5.)
                rows.append(dict(system=system,ebv=row.ebv,mjd=row.mjd,model=label,T=T,r_earth=r,
                    TESS_ppm=pred(r),r_3384ppm=rinv(3384),r_3613ppm=rinv(3613),r_3852ppm=rinv(3852)))
    d=pd.DataFrame(rows)
    print(d[(d.ebv==.03)&(d.system=='ps1')].to_string(index=False))
    d.to_csv('63082902_occultation.csv',index=False)
if __name__=='__main__':main()
