"""Paper 1 photometric reanalysis. Observer-frame days throughout."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import log_ndtr
from scipy.optimize import least_squares
from astropy.io.votable import parse_single_table
from paper1_inputs import SID, ROOT, XP, GROUND

OUT=ROOT/'output'
GAIA=ROOT/'data/gaia_dr4_sn_v3_transits.csv'
REFERENCE={'ASASSN-15lh':57187.,'SN2017hcc':58028.,'SN2015da':57031.}
ZP=25.623715
LH='ASASSN-15lh'


def check_gaia(table):
    rows=[]
    for name,sid in SID.items():
        a=table.loc[table.target_name==name].set_index('transit_id').sort_index()
        p=parse_single_table(XP/f'{sid}_phot.xml').to_table().to_pandas().set_index('transit_id').sort_index()
        # Require exact integer identities. Never round 64-bit IDs via float.
        assert p.index.equals(a.index) and p.index.is_unique and (a.source_id==sid).all() and (p.source_id==sid).all()
        x=parse_single_table(XP/f'{sid}.xml').to_table()
        assert (x['source_id']==sid).all()
        assert set(x['transit_id'])==set(p.index)
        p['g_mjd']=p.g_obs_time+55197.
        delta={}
        for k in ['g_mjd','g_flux','g_flux_error','bp_flux','bp_flux_error','rp_flux','rp_flux_error']:
            np.testing.assert_allclose(a[k],p[k],rtol=1e-7 if k!='g_mjd' else 0,atol=1e-8,equal_nan=True)
            delta['max_abs_'+k]=np.nanmax(abs(a[k]-p[k]))
        rows.append(dict(name=name,source_id=sid,photometry=len(a),spectra=len(x),
                         pre_minus120=sum(a.dt_days < -120),**delta))
    return pd.DataFrame(rows)


def get_ground(folder):
    data={}
    for name in SID:
        t=pd.read_csv(Path(folder)/f'{name}.csv')
        if 'is_limit' not in t:
            t['is_limit']=0
        if not set(t.is_limit).issubset({0,1}) or t[['mjd','band','mag']].isna().any().any():
            raise ValueError(f'{name} invalid times, magnitudes or censoring flags')
        data[name]=t.sort_values('mjd')
    return data


def visits(t, y, e):
    """Combine clusters separated by less than 0.5 d, with an empirical error floor."""
    k=np.argsort(t)
    t,y,e=map(lambda a: np.asarray(a)[k],(t,y,e))
    edges=np.flatnonzero(np.diff(t)>.5)+1
    cells=[]
    for j in np.split(np.arange(len(t)),edges):
        w=1/e[j]**2
        cells.append((np.average(t[j],weights=w),np.average(y[j],weights=w),
                      max(w.sum()**(-.5), np.std(y[j])/np.sqrt(len(j))),len(j)))
    return np.array(cells).T


def early_data(gaia,ground):
    a=gaia[gaia.target_name==LH].sort_values('g_mjd')
    b=a.loc[a.dt_days < -120,'g_flux']
    h=b.median()
    mad=1.4826*(b-h).abs().median()
    s=a[a.g_mjd.between(57100,57210)]
    t,g,ge,n=visits(s.g_mjd.to_numpy(),s.g_flux.to_numpy()-h,s.g_flux_error.to_numpy())
    # Independent visit scatter plus a common nuisance offset fitted below.
    e=np.sqrt(ge**2+mad**2+(.05*g)**2)
    obs=pd.DataFrame(dict(mjd=t,band='G',flux=g/2500.,error=e/2500.,limit=False,n=n))
    v=ground[LH].query('band=="V" and 57100 < mjd < 57210')
    f=10**(-.4*(v.mag-17))
    ve=f*np.hypot(.4*np.log(10)*v.mag_err,.05)
    obs=pd.concat([obs,pd.DataFrame(dict(mjd=v.mjd,band='V',flux=f,error=ve,
                                         limit=v.is_limit==1,n=1))],ignore_index=True)
    return obs,dict(pre_count=len(b),host=h,host_mad=mad,host_se=1.253*mad/np.sqrt(len(b)),
                    early_mjd=t[1],early_G=ZP-2.5*np.log10(g[1]),delta_g=g[1],
                    statistical_error=ge[1],effective_error=e[1],post_visit_size=n[-1])


def shape(t,t0,alpha,peak,decay,curved):
    x=np.clip((t-t0)/(peak-t0),0.,1.)
    rise=x**alpha
    if curved:
        rise*=np.exp(alpha*(1-x))
    return rise*10**(-.4*decay*np.maximum(t-peak,0)/100)


def fit_early(obs,meta,label,peak=57178.5,nsig=3,curved=False,drop=False,fixed=False,
              color=False,constrain=False,profile=False):
    s=obs.copy()
    if drop:
        s=s[~((s.band=='G') & s.mjd.between(57144,57145))]
    t,y,err,lim,gb=[x.to_numpy() for x in (s.mjd,s.flux,s.error,s.limit,s.band=='G')]
    # s: V normalized to 17 mag; G to 2500 e-/s. A separate amplitude per filter.
    # Free colour sensitivity allows a 0.35 mag G offset before peak.
    host_se=meta['host_se']/2500
    lo=57108.915 if constrain else 57060.
    hi=float(t[gb & (t>57140)].min()) if not drop else float(t[~gb & ~lim].min())
    bounds=([lo-57100,.05,.01,.01,0.,-8.,-6.],[hi-57100,8.,5.,5.,6.,8.,6.])
    def res(x):
        dt,a,av,ag,d,h,c=x
        f=shape(t,57100+dt,a,peak,d,curved)
        g=ag*10**(-.4*.35*c*(t<peak))
        model=f*np.where(gb,g,av)+gb*h*host_se
        r=(model[~lim]-y[~lim])/err[~lim]
        # P(measured flux < published threshold), not a measurement at zero.
        cens=np.sqrt(-2*log_ndtr(nsig*(1-model[lim]/y[lim])))
        return np.r_[r,cens,h,c]
    free=np.array([True,not fixed,True,True,True,True,color])
    def opt(start,mask):
        def expand(p):
            v=start.copy()
            v[mask]=p
            return v
        sol=least_squares(lambda p:res(expand(p)),start[mask],
                          bounds=(np.array(bounds[0])[mask],np.array(bounds[1])[mask]),
                          xtol=1e-8,gtol=1e-8,ftol=1e-8,max_nfev=600)
        if not sol.success:
            raise RuntimeError(sol.message)
        return 2*sol.cost,expand(sol.x)
    val,x=min((opt(np.array([start,2. if fixed else al,1.1,1.2,1.,0.,0.]),free)
               for start,al in [(12.,1.5),(34.,.6),(42.,.3)]),key=lambda p:p[0])
    row=dict(case=label,t0=57100+x[0],alpha=x[1],peak=peak,V_amp=x[2],G_amp=x[3],decline=x[4],
             host_pull=x[5],color_shift=.35*x[6],deviance=val,n_det=sum(~lim),n_limit=sum(lim),
             limit_sigma=nsig,curved=curved)
    grid=[]
    if profile:
        mask=free.copy()
        mask[0]=False
        for day in np.unique(np.r_[np.arange(lo,hi,.5),hi-np.geomspace(1.e-5,6.,120),row['t0']]):
            xx=x.copy()
            xx[0]=day-57100
            cost,xx=opt(xx,mask)
            grid.append(dict(case=label,t0=day,alpha=xx[1],delta=cost-val))
        for level,cut in [(68,1.),(95,3.84146)]:
            ok=[p['t0'] for p in grid if p['delta']<=cut]
            row[f'lo{level}']=min(ok)
            row[f'hi{level}']=max(ok)
        if not fixed:
            amask=free.copy()
            amask[1]=False
            ag=[]
            for alpha in np.unique(np.r_[np.geomspace(.05,8.,140),x[1]]):
                xx=x.copy()
                xx[1]=alpha
                # The timing valley can be very narrow near first light.
                init=xx.copy()
                init[0]=min(hi-57100-.00001,35.)
                cost,z=min([opt(xx,amask),opt(init,amask)],key=lambda pair:pair[0])
                ag.append((alpha,cost-val))
            for level,cut in [(68,1.),(95,3.84146)]:
                ok=[a for a,d in ag if d<=cut]
                row[f'alpha_lo{level}']=min(ok) if min(ok)>.05 else np.nan
                row[f'alpha_hi{level}']=max(ok) if max(ok)<8. else np.nan
    return row,grid


def linear_fit(x,y,sig):
    # A free intercept per band. Scale jitter until chi2/dof reaches one.
    x=np.asarray(x)/100
    D=np.column_stack([np.ones(len(x)),x])
    def solve(jit):
        w=1/(sig**2+jit**2)
        cov=np.linalg.inv((D.T*w)@D)
        coef=cov@((D.T*w)@y)
        return coef,cov,np.sum(w*(y-D@coef)**2)
    from scipy.optimize import brentq
    dof=len(x)-2
    jit=0. if solve(0.)[2]<=dof else brentq(lambda j:solve(j)[2]-dof,0,10)
    b,cov,_=solve(jit)
    return b[0],b[1],np.sqrt(cov[1,1]),jit


def tails(gaia,ground):
    rows,points,colors=[],[],[]
    for name in ['SN2017hcc','SN2015da']:
        a=gaia[gaia.target_name==name].sort_values('g_mjd')
        ref=REFERENCE[name]
        assert np.allclose(a.g_mjd-ref,a.dt_days)
        tail=a[a.dt_days > (750 if name=='SN2017hcc' else 1500)]
        # No uncontaminated host measurement: bracket with no subtraction and
        # a deliberately aggressive fraction of the last-season median.
        b=ground[name]
        for tag,low,high in [('matched',140,680), ('narrow',200,575),('overlap',240,575),
                            ('original',100 if name=='SN2017hcc' else 140,680 if name=='SN2017hcc' else 840)]:
            data=[]
            for band in ['V','r','g','B','i']:
                sub=b[(b.band==band)&(b.is_limit==0)&(b.mag_err>0)&(b.mjd-ref).between(low,high)]
                if len(sub)>=4:
                    data.append((band,0.,sub.mjd-ref,sub.mag,sub.mag_err))
            q=a[a.dt_days.between(low,high)]
            for frac in [0,.5,1.]:
                host=frac*tail.g_flux.median()
                flux=q.g_flux-host
                if (flux<=0).any():
                    raise ValueError('non-positive excess within sensitivity window')
                data.append(('G',host,q.dt_days,ZP-2.5*np.log10(flux),1.085736*q.g_flux_error/flux))
            for band,host,t,m,e in data:
                vt,vm,ve,n=visits(t.to_numpy(),m.to_numpy(),e.to_numpy())
                if len(vt)<4:
                    continue
                intercept,slope,se,jitter=linear_fit(vt,vm,ve)
                rows.append(dict(name=name,window=tag,low=low,high=high,band=band,host=host,
                                 n=len(t),n_visits=len(vt),first=vt.min(),last=vt.max(),
                                 intercept=intercept,slope=slope,se=se,jitter=jitter))
                if tag=='matched' and host==0:
                    points.extend(dict(name=name,band=band,phase=tt,mag=mm,err=ee)
                                  for tt,mm,ee in zip(vt,vm,ve))
        for frac in [0,.5,1.]:
            for start,end in [(0,110),(450,680)]:
                u=a[a.dt_days.between(start,end)].dropna(subset=['bp_flux','rp_flux','bp_flux_error','rp_flux_error'])
                bp=u.bp_flux-frac*tail.bp_flux.median()
                rp=u.rp_flux-frac*tail.rp_flux.median()
                ok=(bp>3*u.bp_flux_error)&(rp>3*u.rp_flux_error)
                col=.556681-2.5*np.log10(bp[ok]/rp[ok])
                colors.append(dict(name=name,fraction=frac,start=start,end=end,n=len(u),usable=sum(ok),
                                   median=col.median(),q25=col.quantile(.25),q75=col.quantile(.75)))
    return pd.DataFrame(rows),pd.DataFrame(points),pd.DataFrame(colors)


def run(transits,ground_dir,out=OUT):
    out.mkdir(exist_ok=True,parents=True)
    gaia=pd.read_csv(transits,dtype={'source_id':'int64','transit_id':'int64'})
    check_gaia(gaia).to_csv(out/'gaia_audit.csv',index=False)
    ground=get_ground(ground_dir)
    obs,meta=early_data(gaia,ground)
    pd.DataFrame([meta]).to_csv(out/'early_host.csv',index=False)
    obs.to_csv(out/'early_data.csv',index=False)
    rows,grid=[],[]
    for label,params in [('joint',{}),('omit_early_G',dict(drop=True)),('alpha2',dict(fixed=True)),
                          ('curved',dict(curved=True)),('colour',dict(color=True)),('5sigma',dict(nsig=5)),
                          ('peak_early',dict(peak=57173.5)),('peak_late',dict(peak=57183.5)),
                          ('hard_bracket',dict(constrain=True))]:
        r,p=fit_early(obs,meta,label,profile=label in ('joint','omit_early_G','curved','colour','alpha2'),**params)
        rows.append(r)
        grid.extend(p)
        print(r,flush=True)
    pd.DataFrame(rows).to_csv(out/'early_fits.csv',index=False)
    pd.DataFrame(grid).to_csv(out/'onset_profile.csv',index=False)
    for name,df in zip(['decline','tail_data','colour'],tails(gaia,ground)):
        df.to_csv(out/f'{name}.csv',index=False)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--transits-csv',type=Path,default=GAIA)
    parser.add_argument('--ground-csv-dir',type=Path,default=GROUND)
    parser.add_argument('--output-dir',type=Path,default=OUT)
    args=parser.parse_args()
    run(args.transits_csv,args.ground_csv_dir,args.output_dir)


if __name__=='__main__':
    main()
