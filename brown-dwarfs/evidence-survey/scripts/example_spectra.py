"""Check the fitted physical examples at three B spectroscopic epochs.
The B spectra did not select or refit these trajectories. Also evaluate the
existing candidate calendars, without generating any artificial measurements.
"""
import os,sys,time,csv
import numpy as np
import host_linear as l
test=sys.argv[1]=='check'
sys.argv=[sys.argv[0],'7']
import identifiable as old
from trajectory import direct,rebound
from infraprofile import locations,profile,integrate,table
def get(p):
    with p.open()as fp:return list(csv.DictReader(fp))
def main():
    base=l.R.parents[1]
    m,x,h,H,C,keep,version,chi=old.model()
    W,_,_=l.whiten(np.vstack([m.A,np.zeros((1,m.A.shape[1]))]),C,np.r_[m.y,0.],keep)
    iid=list(m.d['ins']).index('Gaia')
    rv=m.d['ii']==iid
    assert rv.sum()==51
    mask=C[-m.nr-1:-1,-m.nr-1:-1][np.ix_(rv,rv)]
    w=np.linalg.solve(mask,np.ones(sum(rv)));variance=1./w.sum();w*=variance
    g=m.d['yr'][rv]
    t=m.d['tr'][rv]
    kpic=table('kpic_marks.csv')
    tk,yk,sk=np.array([[float(r[k])for r in kpic]for k in ('mjd_approx','v_rel_mps','sigma')])
    th=locations('sepB');assert len(th)==1
    date=[r for r in get(base/'inputs'/'sum_windows.csv')if r['hd']=='206893']
    dates=np.array([float(r['bmjd'])for r in date])
    assert np.all(np.diff(dates)>0.)
    archive=np.r_[tk,th]
    future=[];control=[]
    limit=[0,7,13,24] if test else range(51)
    for j in limit:
        path=l.R/f'example_{j}.csv'
        if j==49 and not path.exists():path=l.R/f'replica_{j}.csv'
        r,=get(path)
        assert int(r['job'])==j
        if r['N_ok']!='1':continue
        h=r['model'].replace('0','')
        q=np.array([float(r['N_x'+str(i)])for i in range(16+7*len(h))])
        seen=direct(m,q,h,eps=1.e-10)
        a=W@np.r_[m.y-seen,m.d['ma']-q[12]]
        assert abs(a@a-float(r['N_chi']))<1.e-5,(j,a@a,r['N_chi'])
        # Profile the stellar zero point conditional on that trajectory.
        gm=w@(g-seen[-m.nr:][rv])
        u,va,vb,vc=direct(m,q,h,epoch=archive,eps=1.e-10,with_c=True)
        np.testing.assert_allclose(vb-va,u,rtol=0.,atol=1.e-8)
        other=dict(job=j,model=r['model'],origin=r['origin'],sign=r['sign'],ecc=r.get('ecc_b',''),
                   status=r['status'],n_gaia=len(g),gamma=gm,sd=np.sqrt(variance),
                   yh=th[0],rvh=vb[-1,2]+gm,d_kpic=np.diff(yk)[0],direct_chi=a@a)
        for b in ('B','rel'):
            z=vb if b=='B' else u
            delta=np.diff(z[:2,2])[0]
            other['prediction_'+b]=delta
            for shared in (0,590):
                sig=np.sqrt(sum(sk**2+25.**2-shared**2))
                other['sigma_'+str(shared)]=sig
                other['cost_'+b+str(shared)]=((delta-other['d_kpic'])/sig)**2
        control.append(other)
        if r['status']=='retained' and r.get('tight_status','retained')=='retained':
            u,A,B,F=direct(m,q,h,epoch=dates,eps=1.e-10,with_c=True)
            for k,row in enumerate(date):
                coords=dict(job=j,model=r['model'],date=row['utc'],season=row['season'],time=dates[k])
                for name,data in [('a',A),('b',B),('rel',u),('c',F)]:
                    for key,value in zip(('e','n','rv'),data[k]):coords[name+'_'+key]=value
                future.append(coords)
    with np.load(base/'hirise'/'profile.npz')as f:
        vout=np.array([[r['rvh']*.001]for r in control])
        vv=np.full(len(control),variance*1.e-6)
        for tag,mask,res,amp,sigma in [('source',90,1.,.05,1.),('strict',97,1.,.05,1.),
                  ('cold',90,1.,.05,.2),('soft',90,1.5,.05,1.),('broad',90,1.,.10,1.)]:
            z,p=profile(f,th,mask,0,amp,sigma,res)
            for ref in ([0.,1.,3.] if tag=='source'else [1.]):
                y=integrate(z,p,vout,vv,ref,97)
                low=integrate(z,p,vout,vv,ref,49)
                key=tag+str(int(ref));errs=abs(np.log(y/low))
                for i,r in enumerate(control):
                    r['H_'+key]=-2.*np.log(y[i]/y[0])
                    r['error_'+key]=errs[i]
    for r in control:
        base=control[0]
        r['delta_sky']=r['direct_chi']-base['direct_chi']
        r['delta_K']=r['cost_B0']-base['cost_B0']
        r['delta_B']=r['delta_K']+r['H_source1']
        r['delta_total']=r['delta_B']+r['delta_sky']
        print(r['job'],r['delta_sky'],r['delta_B'],r['delta_total'],flush=True)
    prefix='probe_' if test else ''
    l.emit(prefix+'held_spectra',control)
    l.emit(prefix+'held_predictions',future)
    print(len(control),len(future),len(date))
if __name__=='__main__':main()
