"""Sensitivity tests using the Montreal tables. A viable double WD is a counterexample, not a classification."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.interpolate import RegularGridInterpolator
from astropy.constants import M_sun,M_jup
import argparse,hashlib,requests
R=(M_sun/M_jup).value
HASH={'DA':'38e4750f5b16031ea71bcb463dedc4dd1f853e5d','DB':'1d6b5dca00dd7c29523e740c97f59b0e87da2a0d'}
def grid(root):
    rows=[]
    for typ,digest in HASH.items():
        path=root/(typ+'.txt')
        if not path.exists():
            root.mkdir(parents=True,exist_ok=True)
            r=requests.get(f'https://raw.githubusercontent.com/cylammarco/WDPhotTools/main/src/WDPhotTools/wd_photometry/Table_{typ}_13012021.txt',timeout=60)
            r.raise_for_status();path.write_bytes(r.content)
        b=path.read_bytes()
        if hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()!=digest: raise ValueError('unexpected model grid')
        x=np.loadtxt(path,skiprows=2);assert x.shape[1]==44
        T=np.unique(x[:,0]);g=np.unique(x[:,1])
        axes=(g,np.log10(T))
        f=RegularGridInterpolator(axes,x.reshape(len(g),len(T),-1))
        y=f(np.stack(np.meshgrid(np.linspace(7,9,21),np.linspace(np.log10(3700),np.log10(90000),103)),axis=-1).reshape(-1,2))
        y=y[(y[:,43]>=0)&(y[:,43]<13.8e9)&(y[:,2]>=0.15)]
        tab=pd.DataFrame(y[:,[0,1,2,38,39,40,10,12,17,43]],columns='T g m G B R J K W1 age'.split())
        tab['atm']=typ;rows.append(tab)
    return pd.concat(rows,ignore_index=True)
def mass(f,m):
    f=np.asarray(f);lo=np.zeros_like(f);hi=f+2*m
    for _ in range(56):
        x=(lo+hi)/2; small=x**3 < f*(m+x)**2
        lo=np.where(small,x,lo);hi=np.where(small,hi,x)
    return (lo+hi)*R/2
def pars(t,i,pre):
    return {pre+k:t[k].iloc[i] for k in ['atm','T','g','m','age']}
def fit(row,t,ag,dual=True):
    col=row.bp_rp-0.5*ag
    g=row.MG-ag
    # Work in (MG, BP-RP, ln f^(1/3)). The first and last share parallax.
    vp=(row.parallax_error/row.parallax_corrected_mas)**2
    vg=(1.086/row.phot_g_mean_flux_over_error)**2+0.05**2+(5/np.log(10))**2*vp
    vc=(1.086/row.phot_bp_mean_flux_over_error)**2+(1.086/row.phot_rp_mean_flux_over_error)**2+0.04**2
    va=(1/row.snr)**2+(2/3*row.period_error/row.period)**2+vp
    cov=-5/np.log(10)*vp
    score=(t.G-g)**2/vg+(t.B-t.R-col)**2/vc
    i=score.idxmin()
    result=dict(source_id=row.source_id,ag_test=ag,single_score=score[i],**pars(t,i,'single_'),dark_Mj=mass(row.fm,t.m[i]).item(),single_J=t.J[i],single_W1=t.W1[i])
    if not dual:return result
    # Search ordinary luminous WD pairs. Primary = brighter in G.
    sub=t[(t.m>=0.45)&(t.m<=1.20)&(t.G>=g-max(0.45,5*np.sqrt(vg)))].copy()
    a=sub[(sub.G<=g+0.76+max(0.45,5*np.sqrt(vg)))].index.values
    b=sub.index.values
    if not len(a):return result
    G,B,Rp,J,W1=[10**(-0.4*t[k].to_numpy()) for k in ['G','B','R','J','W1']]
    m=t.m.to_numpy()
    best=1e30
    for ii in range(0,len(a),80):
        u=a[ii:ii+80,None]
        fl=G[u]+G[b]
        beta=G[b]/fl
        dg=-2.5*np.log10(fl)-g
        dc=-2.5*np.log10((B[u]+B[b])/(Rp[u]+Rp[b]))-col
        mt=m[u]+m[b]
        eta=np.abs(m[b]/mt-beta)*np.cbrt(mt)
        dx=np.log(np.maximum(eta,1e-14)/np.cbrt(row.fm))
        q=dg*dg/vg+dc*dc/vc+(dx-cov*dg/vg)**2/(va-cov*cov/vg)
        q[beta>0.5]=np.inf
        j,k=np.unravel_index(q.argmin(),q.shape)
        if q[j,k]<best:
            best=q[j,k]
            h=u[j,0];l=b[k]
            result.update(double_score=best,beta_G=beta[j,k],pair_a0_mas=eta[j,k]*(row.period/365.25)**(2/3)*row.parallax_corrected_mas,
                        pair_MG=dg[j,k]+g,pair_BPRP=dc[j,k]+col,
                        pair_J=-2.5*np.log10(J[h]+J[l]),pair_W1=-2.5*np.log10(W1[h]+W1[l]),
                        **pars(t,h,'wd1_'),**pars(t,l,'wd2_'))
    return result
def run(root,src,out):
    t=grid(root)
    x=pd.read_csv(src)
    d=x[x.nss.isin(['no_astrometry','acc_only'])].copy()
    assert len(d)==46
    for m in [.15,.30,.45,.60,.65,.80]:
        d[f'Mj_M1_{m:.2f}']=mass(d.fm,m)
    for n in (1,2,3):
        low=(np.maximum(d.semi_major_axis-n*d.semi_major_axis_error,0)/(d.parallax_corrected_mas+n*d.parallax_error))**3*(365.25/(d.period+n*d.period_error))**2
        high=((d.semi_major_axis+n*d.semi_major_axis_error)/(d.parallax_corrected_mas-n*d.parallax_error))**3*(365.25/(d.period-n*d.period_error))**2
        d[f'lo{n}_045']=mass(low,.45);d[f'hi{n}_080']=mass(high,.80)
        d[f'lo{n}_015']=mass(low,.15)
    for m in [13,80]:d[f'M1crit_{m}']=np.sqrt((m/R)**3/d.fm)-m/R
    d['nominal_cycles']=5.5*365.25/d.period
    d['pmag']=d.phot_g_mean_mag<18
    d['plx_snr_proxy']=d.parallax_corrected_mas/d.parallax_error
    d['Kphot_kms']=29.7847*(d.semi_major_axis/d.parallax_corrected_mas)*365.25/d.period*np.sin(np.deg2rad(d.inclination))/np.sqrt(1-d.eccentricity**2)
    rows=[]
    for r in d.itertuples(index=False):
        for ag in [0,0.1,0.3]:
            rows.append(fit(r,t,ag,dual=(ag==0 or r.fm<0.005)))
    fits=pd.DataFrame(rows)
    d=d.merge(fits[fits.ag_test==0],on='source_id',validate='1:1')
    out.mkdir(parents=True,exist_ok=True)
    d.to_csv(out/'screen.csv',index=False)
    fits.to_csv(out/'cooling_fits.csv',index=False)
    for k,b in d.groupby('nss'):
        print(k,len(b),'G >=18',sum(~b.pmag),'double score <9',sum(b.double_score<9),'single CMD <80',sum(b.dark_Mj<80))
        print({s:int((b[s]<80).sum()) for s in b.columns if s.startswith(('Mj_','lo','hi'))})
        print({s:int((b[s]<13).sum()) for s in b.columns if s.startswith(('Mj_','lo','hi'))})
    print(d[['source_id','dark_Mj','single_m','single_T','single_score','double_score','wd1_m','wd2_m','beta_G','M1crit_80','lo2_045','hi2_080','Kphot_kms']].head(9).round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path('observ'))
    p.add_argument('--src',type=Path,default=Path('data/wd_parent.csv'))
    p.add_argument('--out',type=Path,default=Path('data'))
    run(**vars(p.parse_args()))
