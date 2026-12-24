"""Audit the released Gaia CCD data and construct independent along-scan likelihoods.

The NSS counts are compared to, and never substituted for, the epoch mask.
The ESA source-update code is only used for a catalogue reconstruction diagnostic.
"""
import csv
from pathlib import Path
import json
import sys
import numpy as np
from astropy.table import Table
from astropy.time import Time

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'work'
OUTPUT=WORK/'inference'
sys.path.insert(0,str(ROOT))
from orbit import SOURCE,REFERENCE
RAD_MAS=206264806.24709636
RV=5.051237
def catalog(name):
    with (OUTPUT/(name+'.csv')).open() as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==1 and int(rows[0]['source_id'])==SOURCE
    return rows[0]

class CCD:
    def __init__(self):
        tab=Table.read(WORK/'epoch.xml',format='votable')
        assert set(tab['source_id'])=={SOURCE}
        mask=np.ma.filled(np.ma.vstack(tab['used_by_agis_al']),False).astype(bool)
        self.n_all=len(tab)
        order=np.argsort(np.array([row[1] for row in tab['obs_time_tcb']]))
        order=order[mask[order].any(axis=1)]
        self.transits=np.asarray(tab['transit_id'])[order]
        rows=tab[order]
        def col(k):
            cols=np.ma.vstack(rows[k]).astype(float)
            return np.ma.filled(np.broadcast_to(cols,mask[order].shape,subok=True),np.nan)
        self.n=len(order)
        valid=np.isfinite(col('centroid_pos_error_al'))&np.isfinite(col('centroid_pos_al'))
        valid[:,0]=False # sky mapper
        assert not (mask[order]&~valid).any()
        self.good=mask[order][valid]
        self.group,self.af=np.where(valid)
        self.t=(col('obs_time_tcb')[valid]+col('obs_time_bary_corr')[valid])/86400e9
        self.jd=Time(2455197.5,self.t,format='jd',scale='tcb').tdb.jd
        self.year=self.t/365.25-7.5
        self.err=col('centroid_pos_error_al')[valid]
        self.measured=col('centroid_pos_al')[valid]
        self.gate=col('gates')[valid].astype(int)
        self.u=np.deg2rad(col('scan_pos_angle')[valid])
        self.pf=col('parallax_factor_al')[valid]
        self.cf=col('colour_factor_al')[valid]
        self.noise=float(tab['agis_source_excess_noise'][0])
        self.ra0=float(tab['ra0'][0]);self.dec0=float(tab['dec0'][0])
        self.period=np.zeros(len(self.t),int)
        tm=np.array([self.t[self.group==i].mean() for i in range(self.n)])
        self.period=np.cumsum(np.r_[0,np.diff(tm)>4])[self.group]
        assert (self.n_all,self.n,len(self.t),int(self.good.sum()),len(np.unique(self.period)))==(105,77,683,679,40)
        assert np.all(self.err>0) and np.all(np.isfinite(self.design()))
    def design(self):
        T=self.year
        s,c=np.sin(self.u),np.cos(self.u)
        kr=RV*86400*365.25/149597870.7*23.84/RAD_MAS
        # Order matches the ESA source update, DR4 CC BY. The last four columns
        # use the published AGIS jerk convention with T_A=1.5 and T_B=2.0 yr.
        f=1/(1+kr*T)
        U=(T*T-1.5**2)/2; V=T*(T*T-2.**2)/6
        return np.array([s,c,self.pf*f,s*T*f,c*T*f,self.cf,s*U,c*U,s*V,c*V]).T
    def rows(self,mode='ccd',seed=260124):
        choose=self.good.copy()
        err=self.err.copy()
        if mode=='gate4':choose&=self.gate==4
        elif mode=='thin':
            # A count-matched, transit-stratified stress test. No claim that
            # these particular CCDs reproduce the unpublished NSS selection.
            rng=np.random.default_rng(seed)
            protected=np.array([rng.choice(np.flatnonzero((self.group==g)&choose)) for g in range(self.n)])
            pool=np.setdiff1d(np.flatnonzero(choose),protected)
            choose[rng.choice(pool,int(choose.sum())-552,replace=False)]=False
        elif mode=='all':choose[:]=True
        elif mode=='additional':err=np.hypot(err,self.noise)
        elif mode=='weight':
            with (OUTPUT/'gaia_audit.json').open() as file:w=json.load(file)['six_weights']
            err[choose]/=np.sqrt(w)
        elif mode not in ['ccd','transit','period']:raise ValueError(mode)
        g=self.period if mode=='period' else self.group
        t=self.jd[choose]
        X=self.design()[:,[0,1,3,4,2,5]][choose]
        val=self.measured[choose]-X[:,:4]@REFERENCE[:4]
        # Use the raw colour coefficient. Its fitted linear multiplier has
        # a zero-centred normal prior of width 0.085e-3 per nm in the full fit.
        ans=np.column_stack([t,np.ones(len(t)),val,err[choose],g[choose],X,np.zeros((len(t),5))])
        if mode=='transit':
            W=(np.arange(self.n)[:,None]==g[choose])/err[choose]**2
            sigma=W.sum(1)**-.5
            ans=(W*sigma[:,None]**2)@ans
            ans[:,1]=1.;ans[:,3]=sigma;ans[:,4]=np.arange(self.n)
        return ans

def audit():
    sys.path.insert(0,str(OUTPUT/'gaia-supdate-main'/'src'))
    from gaiasupdate.solver import DesignEquation,agis_weight_function
    c=CCD()
    results={}
    for n,name in [(6,'all_source_astrometry'),(10,'nss_acceleration_astro')]:
        ref=catalog(name)
        var0=float(ref['astrometric_excess_noise'])
        fields=['ra','dec','parallax','pmra','pmdec','pseudocolour','acceleration_ra','acceleration_dec','derivative_acceleration_ra','derivative_acceleration_dec'][:n]
        sigma=np.array([float(ref[k+'_error']) for k in fields])
        target=np.array([float(ref[k]) for k in fields])
        target[0]=(target[0]-c.ra0)*3.6e6*np.cos(np.deg2rad(c.dec0));target[1]=(target[1]-c.dec0)*3.6e6
        reports={}
        for variant,noise in [('agis',c.noise),('reported',var0),('fit',None),('all_af',c.noise)]+([('jitter',float(ref['astrometric_jitter']))] if n==10 else []):
            keep=c.good if variant!='all_af' else np.ones(len(c.t),bool)
            X=c.design()[keep,:n];y=c.measured[keep];err=c.err[keep]
            prior=np.array([None]*5+[.085e-3]+[None]*(n-6))
            solver=DesignEquation(dict(design_matrix_coefficients=X,dependent_variable=y,dependent_variable_error=err,gaussian_priors=prior))
            r=solver.solve(solver='agis',total_variance=None if noise is None else err**2+noise**2)
            model=r['parameters']
            residual=y-X@model
            if noise is None:noise=float(r['excess_noise'])
            weights=agis_weight_function(residual/np.hypot(err,noise))
            if n==6 and variant=='agis':results['six_weights']=weights.tolist()
            diff=model-target
            diff[5]=np.nan # coefficient is relative to the internal colour reference
            ratio=diff/sigma
            chi=((residual/err)**2).sum()
            print(n,variant,'count',int((weights>=.2).sum()),'chi2_raw %.3f'%chi,'diff (uas)',np.round(1000*diff,3),'max sig %.3f'%np.nanmax(abs(ratio)),flush=True)
            reports[variant]=dict(inputs=len(y),noise=float(noise),agis_solver_n=int(r['n_measurements']),parameters=model.tolist(),chi2_raw=float(chi),
                n_weight_ge_point2=int((weights>=.2).sum()),max_standardized_diff_without_colour=float(np.nanmax(abs(ratio))),
                differences_without_colour=[float(v) if np.isfinite(v) else None for v in diff])
        results[name]=dict(names=fields,values=target.tolist(),errors=sigma.tolist(),variants=reports,
            catalogue_good=int(ref['astrometric_n_good_obs_al']),catalogue_count=int(ref['astrometric_n_obs_al']),
            catalogue_chi2=float(ref['astrometric_chi2_al']),catalogue_transits=int(ref.get('matched_observations_used',ref.get('astrometric_matched_transits'))))
    results['sample']=dict(epoch_rows=c.n_all,transits=c.n,periods=int(c.period.max()+1),finite_AF=int(len(c.t)),used_by_agis_al=int(c.good.sum()),
                           gates={str(k):int(np.sum(c.good&(c.gate==k))) for k in np.unique(c.gate)})
    (OUTPUT/'gaia_audit.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':audit()
