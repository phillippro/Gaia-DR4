"""Recompute visit photometry, forward-projected RP fluxes and comparison to ground data."""
from pathlib import Path
from functools import lru_cache
from xml.etree import ElementTree as ET
import numpy as np
from scipy.constants import c, parsec
import pandas as pd

ROOT=Path(__file__).resolve().parent
IN=ROOT/'data'; OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
DA='SN2015da'; HCC='SN2017hcc'
# Zero MJD, redshift, distance (Mpc), foreground+adopted host colour excess, Gaia source.
SN={DA:(57030.445,.0067,53.2,.98,1496996424227576192),
    HCC:(58027.4,.0168,72.9,.091/3.1,2421760195100133632)}
WINDOWS=[(420,480),(550,630),(740,800)]
SCALE=.4*np.log(10)
def phase(t,n):return (t-SN[n][0])/(1+SN[n][1])
def sphere(D):return 4*np.pi*(D*parsec*1e8)**2
def save(rows,file):
    f=pd.DataFrame(rows)
    f.to_csv(OUT/(file+'.csv'),index=False,float_format='%.11g')
    return f
def read(file):return pd.read_csv(IN/(file+'.csv'))
def result(file):return pd.read_csv(OUT/(file+'.csv'))
def extinction(w,rv=3.1):
    # CCM89, optical wavelength in Angstrom, return A_lambda/E(B-V).
    x=1e4/np.asarray(w);assert np.all((x>=1.1)&(x<=3.3))
    a=np.polynomial.polynomial.polyval(x-1.82,[1.,.17699,-.50447,-.02427,.72085,.01979,-.77530,.32999])
    b=np.polynomial.polynomial.polyval(x-1.82,[0,1.41338,2.28305,1.07233,-5.38434,-.62251,5.30260,-2.09002])
    return a*rv+b
@lru_cache(None)
def filt(band):
    key={'W1':'WISE_W1','W2':'WISE_W2','G':'GAIA4.G'}.get(band,'SDSS_'+band)
    root=ET.parse(IN/(key+'.xml'))
    p={a.get('name'):a.get('value') for a in root.findall('.//PARAM')}
    assert p['WavelengthUnit']=='Angstrom'
    w,y=np.array([[float(v.text) for v in r] for r in root.findall('.//TR')]).T
    assert (np.diff(w)>0).all()
    rsp=y*w**int(p['DetectorType'])
    q=rsp*np.gradient(w); q[[0,-1]]*=.5
    return w,q,float(p['ZeroPoint']),float(p['WavelengthPivot'])
def flux_per_line(n,band):
    # mJy of flat f_nu giving the same integrated signal as a unit fitted line.
    w,q,_,_=filt(band)
    mu=6564.6*(1+SN[n][1]);sigma=40.
    step=np.arange(mu-300.,mu+300.,.1)
    z=np.exp(-.5*((step-mu)/sigma)**2)
    raw=q/np.gradient(w);raw[[0,-1]]*=2
    return 1e-14*np.average(np.interp(step,w,raw),weights=z)/(q@(1e-26*c*1e10/w**2))
@lru_cache(None)
def observations():
    d=read('phot')
    zp=(d.g_mag+2.5*np.log10(d.g_flux))
    assert zp.max()-zp.min()<.00001
    return d,float(zp.median())
def rate_to_mJy():
    return 1000*filt('G')[2]*10**(-.4*observations()[1])
def visits(n,band):
    if band=='G':
        d=observations()[0].query('target_name==@n')
        t=phase(d.g_mjd,n);f=d.g_flux;e=d.g_flux_error
    else:
        d=read(n).query('band==@band and is_limit==0 and mag_err>0')
        assert set(d.system)=={'AB'}
        f=3631e3*10**(-.4*d.mag);e=f*SCALE*d.mag_err;t=phase(d.mjd,n)
    d=pd.DataFrame(dict(t=t,f=f,e=e)).sort_values('t').dropna()
    rows=[]
    for _,v in d.groupby((d.t.diff()>1.).cumsum()):
        rows.append([v.t.mean(),v.f.mean(),max(np.linalg.norm(v.e)/len(v),
                        0 if len(v)==1 else v.f.std()/np.sqrt(len(v))),len(v)])
    return pd.DataFrame(rows,columns=['t','f','e','n'])
def interp(n,band,t):
    v=visits(n,band)
    t=np.atleast_1d(t)
    k=np.searchsorted(v.t.to_numpy(),t)
    assert min(k)>0 and max(k)<len(v)
    a=v.t.values[k-1];b=v.t.values[k]
    w=(t-a)/(b-a)
    mat=np.eye(len(v))
    W=mat[k-1]*(1-w[:,None])+mat[k]*w[:,None]
    return v,W,a,b

def replay():
    """Regenerate reference fits using cached calibration, then compare ten template fits."""
    raw=read('rp_spectra').query('model=="reference"').set_index('tid')
    p=observations()[0].set_index('transit_id')
    with np.load(IN/'bases.npz') as f:bases=dict(f)
    knots=[640,700,755,820,880,960,1040]
    rows=[]
    for n,(_,z,D,ebv,sid) in SN.items():
        coef=[bases['base'+str(k)] for k in knots]
        coef+=[bases[f'{z}_4.0_0']]
        with np.load(IN/f'{sid}_response.npz') as f:
            arrays=[f['rp_'+q] for q in ('tid','matrix','flux','error','mask')]
        # Host reddening at the rest wavelength and foreground at the observed one.
        correction=10**(.4*AH(n))
        for tid,M,y,e,b in zip(*arrays):
            X=M[b]@np.array(coef).T
            A=np.column_stack([X[:,:-1],np.ones(len(X)),X[:,-1]])/e[b,None]
            yy=y[b]/e[b]
            sol,_,rank,_=np.linalg.lstsq(A,yy,rcond=1.e-15)
            assert rank==A.shape[1]
            proj=np.linalg.pinv(A)
            chi=np.sum((yy-A@sol)**2)/(len(yy)-len(sol))
            flux=sol[-1];se=np.linalg.norm(proj[-1])*np.sqrt(max(1.,chi))
            r=raw.loc[tid]
            t=phase(p.loc[tid].g_mjd,n)
            np.testing.assert_allclose([flux,se,t],[r.line,r.el,r.t],rtol=3e-7,atol=2e-7)
            # Integrated cgs flux in units of 1e-14 (same numerical value as 1e-17 W m^-2).
            g=p.loc[tid].g_flux
            rows.append(dict(name=n,tid=tid,t=t,F14=flux,se14=se,Lobs41=flux*1e-55*sphere(D),
                         L41=flux*1e-55*sphere(D)*correction,G=g,Q=1000*flux/g,
                         G_fraction=flux*flux_per_line(n,'G')/(g*rate_to_mJy()),red=chi))
    u=save(rows,'rp_absolute')
    assert len(u)==len(raw)==112
    print('Reproduced',len(u),'RP fluxes and uncertainties from detector samples.')
    return u

def AH(n):
    ebv=SN[n][3]
    gal=.01 if n==DA else ebv
    return (ebv-gal)*extinction(6564.6)+gal*extinction(6564.6*(1+SN[n][1]))

def windows():
    s=read('rp_spectra')
    old=read('rp_windows')
    tab=[];stress=[];contrasts=[]
    rng=np.random.default_rng(31225)
    for n,(_,z,D,ebv,sid) in SN.items():
        lum=1e-55*sphere(D)*10**(.4*AH(n))
        draws=[];qdraws=[]
        for a,b in WINDOWS:
            v=s[(s.name==n)&s.t.between(a,b)].copy().sort_values('t')
            for lab,m in v.groupby('model'):
                stress.append(dict(name=n,model=lab,start=a,F14=m.line.median(),Q=m.q.median()))
            r=v[v.model=='reference']
            orig=old[(old.name==n)&(old.model=='reference')&(old.start==a)].iloc[0]
            L=r.line.to_numpy(); G=r.g.to_numpy()
            assert np.allclose([np.median(L),np.median(G),np.median(L/G)],[orig.line,orig.G,orig.q])
            ids=np.cumsum(np.r_[False,np.diff(r.t)>1])
            visits=np.unique(ids);assert len(visits)==orig.visits
            loo=[np.median(L[ids!=i]) for i in visits]
            eqweights=np.median([np.median(L[ids==i]) for i in visits])
            trials=40000
            x=L[:,None]+r.el.to_numpy()[:,None]*rng.normal(size=(len(L),trials))
            g=G[:,None]+r.eg.to_numpy()[:,None]*rng.normal(size=x.shape)
            fl=np.median(x,axis=0);q=np.median(x/g,axis=0)
            draws.append(fl);qdraws.append(q)
            low,med,high,up=np.percentile(fl,[16,50,84,95])
            f=np.median(L);tab.append(dict(name=n,start=a,end=b,t=r.t.median(),N=len(r),visits=len(visits),
                       F14=f,low=low,med=med,high=high,p95=up,leave_min=min(loo),leave_max=max(loo),
                       visit_median=eqweights,G1000=np.median(G),Q=np.median(L/G),Q16=np.quantile(q,.16),Q84=np.quantile(q,.84),
                       line_G_share=np.median(L/G)*flux_per_line(n,'G')/(1000*rate_to_mJy()),
                       Aha=AH(n),D=D,L41_observed=1e-55*sphere(D)*f,L41=f*lum,L41_lo=low*lum,L41_hi=high*lum))
        rows=tab[-3:]
        for key,a,q in [('F14',draws,False),('Q',qdraws,True)]:
            for i,j in [(0,1),(1,2),(0,2)]:
                u,v=a[i],a[j]
                contrasts.append(dict(name=n,quantity=key,start1=WINDOWS[i][0],start2=WINDOWS[j][0],
                    ratio=rows[j][key]/rows[i][key],low=np.quantile(v/u,.16),high=np.quantile(v/u,.84),
                    drop_fraction=np.mean(v<u)))
    x=save(tab,'window_fluxes');s=save(stress,'line_variants');save(contrasts,'line_changes')
    print(x[['name','t','F14','low','high','p95','visit_median','L41','Q','line_G_share']].round(3).to_string(index=False))
    return x

def ground_da(win):
    u=read('ground_Halpha')
    u['t']=phase(u.jd-2400000.5,DA)
    save(u,'Tartaglia_rest')
    x=win[win.name==DA]
    rows=[]
    for r in x.itertuples():
        y=u.loc[u.t.between(r.start,r.end),'L41']
        rows.append(dict(start=r.start,end=r.end,Gaia=r.L41,ground=y.median(),N=len(y),
                         ground_min=y.min(),ground_max=y.max(),ratio=r.L41/y.median(),
                         ratio_ebv_lo=r.L41/y.median()*10**(-.4*.30*extinction(6564.6)),
                         ratio_ebv_hi=r.L41/y.median()*10**(.4*.30*extinction(6564.6))))
    print(save(rows,'ground_windows').round(3).to_string(index=False))
    near=[]
    for r in result('rp_absolute').query('name==@DA').itertuples():
        k=(u.t-r.t).abs().idxmin()
        if abs(u.t[k]-r.t)<=15.:
            near.append(dict(transit_id=r.tid,t=r.t,jd=u.jd[k],dt=r.t-u.t[k],L41=r.L41,L_ref=u.L41[k],
                             ratio=r.L41/u.L41[k]))
    z=save(near,'ground_pairs')
    print('Nearest spectra within 15 days',len(z),'transits',z.jd.nunique(),'ground epochs')
if __name__=='__main__':
    replay();ground_da(windows())
