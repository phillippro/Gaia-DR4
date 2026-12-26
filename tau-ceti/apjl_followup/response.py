"""Response of a zero-signal circular search to a constant AL error.
No measured AL residual, orbit element or correction coefficient enters the blind peak.
"""
from paths import *
import astrometry as a
from kepler import pal,constants
from simulation import GRID
import aspect
from scipy.optimize import minimize_scalar
from scipy.stats import binomtest
from orientation import alternatives
import sys

def response(t,X):
    q=np.linalg.qr(X)[0]
    minus=-np.ones(len(X))
    u=minus-q@(q.T@minus)
    def proj(A):return A-q@(q.T@A)
    def power(f,full=False):
        D=proj(pal(t,X,1./f,0.,0.))
        b=np.linalg.lstsq(D,u,rcond=None)[0]
        r=u-D@b
        p=1.-r@r/(u@u)
        if full:return p,b
        return p
    theta=2*np.pi/GRID[:,None]*t
    M=np.stack([v*X[:,j] for v in [np.cos(theta),np.sin(theta)] for j in (0,1)],axis=2)
    Q,R=np.linalg.qr(proj(M))
    assert abs(R.diagonal(axis1=1,axis2=2)).min()>1e-8
    trial=np.sum((Q.transpose(0,2,1)@u)**2,axis=1)/(u@u)
    j=trial.argmax()
    f=1./GRID[j]
    fine=minimize_scalar(lambda x:-power(x),bounds=(max(.001,f-.00005),min(.01,f+.00005)),method='bounded',
                         options=dict(xatol=2.e-12))
    if -fine.fun>trial[j]:f=fine.x
    p,b=power(f,True)
    alpha,inc=a.geom(b)
    assert abs(power(1./GRID[j])-trial[j])<1.e-8 and p>=trial[j]-1.e-8
    result=dict(n=len(t),span=np.ptp(t),survival=u@u/len(t),grid_P=GRID[j],grid_response=trial[j],
       opt_P=1./f,response=p,axis=alpha,inclination=inc,R_year=power(1./Y),R_385=power(1./385.2))
    def match(r):
        O=proj(pal(t,X,r.P,r.e,r.t0))
        c=constants(r)
        v=O@c
        w=np.linalg.lstsq(O,u,rcond=None)[0]
        x=O@w
        p=(x@x)/(u@u)
        cos=(v@u)/np.sqrt((v@v)*(u@u))
        return dict(P=r.P,at_P=power(1./r.P),at_P_e_t=p,cosine=cos,cos_max=np.sqrt(p),
                    alignment=cos/np.sqrt(p),offset_uas=(v@u)/(u@u),
                    half_Rayleigh=abs(f-1./r.P)*np.ptp(t)<=.5,cycles=abs(f-1./r.P)*np.ptp(t))
    return result,trial,match

def compute(partial=False):
    m=alternatives()
    m['sample']='family'
    known=out('orbits')
    known['sample']='case'
    rows=[];scans=[];fits=[];aspects=[];detail=[]
    ids=sorted(set(out('targets').source_id)|set(out('extra_targets').source_id))
    for sid in ids:
        if partial and not a.epoch_location(sid).exists():continue
        d=a.epoch(sid)
        z,p,match=response(d.time*Y,d.h)
        t=a.bright().loc[sid]
        av,u=aspect.compute(d,t)
        np.testing.assert_allclose(z['R_year'],av['power_circular'],atol=1.e-9)
        aspects.append(dict(source_id=sid,**av))
        detail.append(u.assign(source_id=sid))
        rows.append(dict(source_id=sid,G=t.phot_g_mean_mag,lon=t.ecl_lon,lat=t.ecl_lat,**z))
        scans.append(p)
        for frame in [m,known]:
            for r in frame[frame.source_id==sid].itertuples():
                fits.append(dict(source_id=sid,label=r.label,sample=r.sample,**match(r)))
    f=pd.DataFrame(rows)
    g=pd.DataFrame(fits).merge(f,on='source_id',validate='many_to_one')
    if not partial:
        assert len(f)==226 and len(g)==165
        np.testing.assert_allclose(g[g['sample']=='family'].set_index('source_id').cosine.sort_index(),
                 out('orientation').set_index('source_id').cos_minus.sort_index(),atol=3e-6)
        save('constant_response',f);save('constant_cases',g)
        save('aspect',aspects);save('aspect_visits',pd.concat(detail,ignore_index=True),16)
        cols=['p%03d'%k for k in range(len(GRID))]
        save('constant_periods',pd.DataFrame(dict(key=cols,period=GRID)),17)
        save('constant_scans',pd.concat([f[['source_id']],pd.DataFrame(scans,columns=cols)],axis=1))
    print(pd.DataFrame(aspects)[['fz_mean','fz_sd','sun_mean','sun_sd','spin_sd','corr_fz','corr_circular','rms_circular','power_circular']].quantile([0.,.5,1.]).round(6).to_string())
    print('central blind peaks',central(f.opt_P).sum(),len(f),f.opt_P.quantile([.1,.5,.9]).round(2).values)
    print(g[g['sample']=='case'][['label','opt_P','response','P','at_P_e_t','cosine','alignment']].round(3).to_string(index=False))
    return f,g

def summarize():
    h=out('orientation')
    f=out('constant_cases')
    d=h.merge(f[f['sample']=='family'].drop(columns='G'),on='source_id',validate='one_to_one')
    d['sector']=np.floor(d.lon/90.).astype(int)+4*(d.lat>0.)
    rows=[];sk=[]
    for run,q in d.groupby('run'):
        for group,k in [('all',q),('G<4',q[q.G<4]),('G<3.81',q[q.G<3.81]),('4-6',q[q.G>=4]),('range',q[q.eligible])]:
            for band,u in [('central',k[k.middle]),('shoulder',k[~k.middle]),('all',k)]:
                for subset,z in [('all',u),('external',u[u.external]),('strict',u[u.strict_sample])]:
                    if not len(z):continue
                    key=dict(run=run,group=group,band=band,subset=subset)
                    v=z.groupby('sector').cosine.mean()
                    signs=(v>0).sum()
                    for j,r in z.groupby('sector'):
                        sk.append(dict(**key,sector=j,n=len(r),pos=(r.cosine>0).sum(),mean=r.cosine.mean(),median=r.cosine.median()))
                    rows.append(dict(**key,n=len(z),near=central(z.opt_P).sum(),match=z.half_Rayleigh.sum(),medP=z.opt_P.median(),
                         power=z.response.median(),at_P=z.at_P.median(),at_e=z.at_P_e_t.median(),
                         medgap=np.median(abs(z.P-z.opt_P)),medabs=z.cosine.abs().median(),
                         corr=z.cosine.median(),align=z.alignment.median(),absalign=z.alignment.abs().median(),
                         sectors=len(v),positive_sectors=signs,sector_mean=v.mean(),sector_p=binomtest(signs,len(v)).pvalue))
    save('response_groups',rows)
    save('sky_check',sk)
if __name__=='__main__':
    test='--partial' in sys.argv
    compute(test)
    if not test:summarize()

