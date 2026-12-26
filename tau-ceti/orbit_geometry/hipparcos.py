"""Phase propagation and weighted Hipparcos-2 comparisons."""
from envelope import *
import os
from refit_ccd import angles
from audit_geometry import direct
UP=Path(os.environ.get('TAU_STUDY',R.parent/'independent_validation')).resolve()
CHECKS=('global','group')
def records(keep_rejection=False,bjd=False):
    assert hashlib.sha256((R/'Mission_plan.md').read_bytes()).hexdigest()==(R/'Mission_plan.sha256').read_text().split()[0]
    path=UP/'inputs/HD10700_hip2.abs'
    expected=pd.read_csv(UP/'training/inputs/scans.tsv',sep='\t').digest_hip.iloc[0]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==expected
    obs=pd.read_csv(path,sep=r'\s+')
    assert len(obs)==72 and obs.SRES.min()>0
    if not keep_rejection:
        obs=obs.drop(index=26).reset_index(drop=True)
        old=pd.read_csv(UP/'output/hip_visits.tsv',sep='\t')
        check(obs.values,old[obs.columns].values)
        assert obs.IORB.nunique()==24
    f=pd.DataFrame(dict(east=obs.CPSI,north=obs.SPSI,pf=obs.PARF,
                  mu_e=obs.CPSI*obs.EPOCH,mu_n=obs.SPSI*obs.EPOCH,year_offset=(1991.25+obs.EPOCH)-2017.5,
                  group=obs.IORB,obs=obs.RES*1e3,sigma=obs.SRES*1e3))
    # The local BJD column is not identical to the published relative epochs.
    # HTOF Table 1 uses EPOCH + J1991.25. Change only orbital times in the sensitivity run.
    f['bjd_minus_epoch']=obs.BJD-(2451545.+(f.year_offset.values+17.5)*Y)
    check(np.max(abs(f.bjd_minus_epoch)),.4945,1.e-5)
    if bjd:f['year_offset']=(obs.BJD-META['reference_epoch_jd'])/Y
    return f

def weighted(d,mode):
    X=design(d)
    y=d.obs.to_numpy()
    w=1./d.sigma.to_numpy()
    groups=d.group.values
    H=np.eye(len(d))
    masks=[(np.ones(len(d),bool),np.ones(len(d),bool))] if mode=='global' else [
        (groups!=g,groups==g) for g in np.unique(groups)]
    for keep,score in masks:
        Z=w[keep,None]*X[keep]
        assert np.linalg.matrix_rank(Z)==X.shape[1]
        H[np.ix_(score,keep)]-=(X[score]@np.linalg.pinv(Z))*w[keep]
    check(H@X,0.)
    L=(w/rms(w))[:,None]*H
    r=L@y
    if len(d)==71 and mode=='global' and np.isclose(d.year_offset.iloc[0],-27.475,rtol=0,atol=1.e-9):
        ref=pd.read_csv(UP/'output/hip_visits.tsv',sep='\t')
        check(H@y,ref.observed_uas)
        check(H@(wave(d,DAYS)[0]@projected(48.,60.,311.)*590),ref.template_590_uas)
        check(rms(r)**2*(w@w),np.sum((ref.observed_uas.values*w)**2))
    return L,r,w@w

def score(d,mode,orb):
    y=d.obs.to_numpy()-orb
    w=1./d.sigma.to_numpy()
    X=design(d)
    g=d.group.to_numpy()
    out=[]
    for k in ([None] if mode=='global' else np.unique(g)):
        keep=np.ones(len(d),bool) if k is None else g!=k
        pred=keep if k is None else ~keep
        b=np.linalg.lstsq(X[keep]*w[keep,None],y[keep]*w[keep],rcond=None)[0]
        out.extend(((y[pred]-X[pred]@b)*w[pred])**2)
    assert len(out)==len(d)
    return sum(out)

def pieces(d,L,grid=4):
    # Adjacent panels share an endpoint. A 0.025 d step controls the long time lever arm.
    for first,last in zip((3736,3794,3852,3910),(3794,3852,3910,3968)):
        x=np.arange(first*grid,last*grid+1)/(10.*grid)
        yield Geometry(d,'base',x,custom=L)

def main():
    controls=read('witnesses')
    out=[];proj=[];curve=[]
    ref=json.loads((UP/'output/hip_check.json').read_text())
    for include,bjd in [(False,False),(True,False),(False,True)]:
        d=records(include,bjd)
        time='BJD' if bjd else 'EPOCH'
        for mode in CHECKS:
            L,r,f=weighted(d,mode)
            s0=f*rms(r)**2
            check(s0,score(d,mode,0.))
            central=direct(d,DAYS,590.,*np.deg2rad([48.,60.,311.]))[0]
            gain=score(d,mode,central)-s0
            if mode=='global' and not include and not bjd:check(gain,-ref['delta_chi2_590'])
            for row in controls.itertuples():
                w=direct(d,row.period,row.alpha,*np.deg2rad([row.i_deg,row.node_deg,row.u_deg]))[0]
                val=f*rms(r-L@w)**2
                check(val,score(d,mode,w))
                proj.append(dict(time=time,n=len(d),fit=mode,tag=row.tag,alpha=row.alpha,K_limit=row.K_limit,
                      half_width=row.half_width,P=row.period,gaia_rms=row.rms,hip_null=s0,hip_with=val,delta=val-s0))
            # Reuse each panel across all radii and K bounds.
            parts={}
            for g in pieces(d,L):
                for a in (590.,350.):
                    for k,df in evaluate(g,r,a,[0.,5.,10.]).items():
                        parts.setdefault((a,k),[]).append(df)
            for (a,k),panels in parts.items():
                q=pd.concat(panels,ignore_index=True)
                if not include and not bjd and k==5:
                    sel=q.drop_duplicates(subset=['days'])
                    curve.append(pd.DataFrame(dict(fit=mode,alpha=a,days=sel.days,
                         delta_low=sel.fixed_low**2*f-s0,delta_high=sel.upper**2*f-s0)))
                for half in (0.,5.8,11.6):
                    b=q[(q.days-DAYS).abs()<=half+1.e-8]
                    ex=b.loc[b.upper.idxmin()]
                    alpha=a
                    lo=b.low.min() if half>0 else b.fixed_low.min()
                    w=template(wave(d,ex.days)[0],ex,a)
                    check(rms(r-L@w),ex.upper)
                    check(score(d,mode,w),ex.upper**2*f)
                    inc,node,u=angles(type('Orbit',(),dict(ex,alpha=alpha)))
                    check(w,direct(d,ex.days,a,*np.deg2rad([inc,node,u]))[0])
                    out.append(dict(time=time,fit=mode,n=len(d),groups=d.group.nunique(),alpha=a,K_limit=k,half_width=half,
                        null=s0,central_change=gain,low_change=f*lo**2-s0,high_change=f*ex.upper**2-s0,day=ex.days,
                        K=ex.K_example,i_deg=inc,node_deg=node,u_deg=u,wrms0=rms(r),wrms_example=ex.upper))
            print('Completed',len(d),mode,'central delta',gain,flush=True)
    save('hip_scores',out)
    save('hip_profiles',pd.concat(curve,ignore_index=True))
    save('hip_projections',proj)
    print(pd.DataFrame(out).query("half_width==11.6 and K_limit==5")[['time','fit','n','alpha','null','low_change','high_change','day']].round(4).to_string(index=False))
if __name__=='__main__':main()
