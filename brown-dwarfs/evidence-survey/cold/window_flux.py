"""Gaia flux, window and astrometric variability at a clock picked on B.

The optical CCD fluxes and along-scan positions are contemporaneous and
can have correlated errors. Wild-sign trials are conditional diagnostics
by visit block, with the same nuisance fit applied to each trial.
"""
from window_test import *
from scipy.stats import chi2
def motion(scans,g,band):
    t,u,v,y,s,J,_=readout(scans,'core',0)
    flux=values(g,band)
    keep=np.isfinite(flux)&(flux>0.)
    if band=='g_clean':keep&=(values(g,'g_used')>=3)
    if sum(keep)<22:return []
    t,u,v,y,s,J,x=[a[keep]for a in (t,u,v,y,s,J,flux)]
    x=np.median(x)/x-1.
    x=np.clip(x,np.quantile(x,.025),np.quantile(x,.975))
    A=np.c_[x*u,x*v]
    V=terms(t,u,v,PSTAR)
    rows=[]
    for na,extra in [('alone',J),('orbit',np.c_[J,V])]:
        j=jitter(extra,y,s);W=projector(extra,y,s,j)[1]
        G=W@A;b=W@y
        if np.linalg.matrix_rank(G)<2:continue
        inv=np.linalg.inv(G.T@G);z=inv@G.T@b
        r=b-G@z
        cov=inv*max(1.e-18,r@r/(len(r)-2))
        gain=b@b-r@r
        sig=(len(b)-2)*gain/(r@r)
        th=np.hypot(*z)
        rows.append(dict(band=band,model=na,n=len(t),sigma=j,motion_E=z[0],motion_N=z[1],
          e_E=np.sqrt(cov[0,0]),e_N=np.sqrt(cov[1,1]),corr=cov[0,1]/np.sqrt(cov[0,0]*cov[1,1]),
          scale=th,flux_rms=np.std(x),induced=th*np.std(x),gain=gain,F=sig/2.,p=ftest.sf(sig/2.,2,len(b)-2)))
    return rows
def diag(key,body,g,k,field,power):
    x=values(g,k)
    u=values(g,'day')-7.5*Y
    if k.endswith('_flux')or k=='g_clean':
        band=k.split('_')[0]
        y=values(g,band+'_obs_time')-7.5*Y
        s=values(g,'g_sigma'if k=='g_clean'else k+'_error')
        use=np.isfinite(x+s+y)&(s>0.)
        if band=='g':
            use&=x>0.
            if k=='g_clean':use&=values(g,'g_used')>=3
        else:use&=values(g,band+'_ok')==1
        name='flux'
    else:
        y=u;s=np.ones(len(g));use=np.isfinite(x+y);name='proxy'
    # W02 has only 19 unflagged transits. Keep a separate descriptive
    # brightness calculation and the existing >=22 rule for motion.
    if use.sum()<(15 if key=='w02' else 20):return
    t=y[use]*(1.-vf.LB)
    f=x[use];err=s[use];med=np.median(f)
    if name=='flux':
        # Normalize in measured flux space, retain negative BP and RP
        # samples and carry a separate noise scale per series.
        scale=abs(med)
        if scale<.000001:return
        err=err/scale
        z=(f-med)/scale
    else:
        # Some contamination vectors are exactly zero on most scans.
        # A vanishing MAD would scale a few values up by ~10^14.
        # Keep the same constant+harmonic test but use the standard
        # deviation as a finite size in this degenerate case.
        if not np.ptp(f):return
        size=1.4826*np.median(abs(f-med))
        z=(f-med)/(np.std(f) if size<=1.e-10 else size)
        err[:]=1.
    D=np.ones((len(z),1))
    if field:
        r=values(g,'row')[use];p=values(g,'fov')[use]
        D=shrink(D,np.c_[np.column_stack([r==i for i in range(1,8)]),p])
    if len(z)-D.shape[1]<9 or np.ptp(z)<.00001:return
    j=jitter(D,z,err)
    s=np.hypot(err,j)
    U=np.linalg.qr(D/s[:,None])[0]
    R=np.eye(len(z))-U@U.T
    b=R@(z/s)
    phase=T*t/PSTAR
    A=np.c_[np.cos(phase),np.sin(phase)]
    G=R@(A/s[:,None])
    Q,H=np.linalg.qr(G)
    v=np.linalg.solve(H,Q.T@b);r=b-G@v
    df=len(z)-D.shape[1]-2
    cov=np.linalg.inv(G.T@G)*(r@r)/df
    amp=np.linalg.norm(v)
    stat=np.linalg.norm(Q.T@b)**2
    F=.5*df*stat/max(r@r,1.e-14)
    T95=np.sqrt(2.*ftest.ppf(.95,2,df)*np.linalg.eigvalsh(cov).max())
    # Resample the same whitened residual by night. A change of sign
    # affects all visits in one connected group with gaps < 1 day.
    ids=groups(u[use],1.);nights=max(ids)+1
    exact=nights<=12;count=(1<<nights)if exact else (1<<power)
    seed=vf.nums(f'ccdflux_{key}_{body}_{k}_{field}')
    rg=np.random.default_rng(seed)
    hc=b if exact else b/np.sqrt(np.clip(R.diagonal(),1.e-6,1.))
    num=0
    for i in range(0,count,1024):
        stop=min(i+1024,count)
        if exact:sign=2.*((np.arange(i,stop)[:,None]>>np.arange(nights))%2)-1.
        else:sign=2.*rg.integers(0,2,size=(stop-i,nights))-1.
        y0=(hc*sign[:,ids])@R
        improve=np.sum((y0@Q)**2,1)
        value=.5*df*improve/np.maximum(np.sum(y0*y0,1)-improve,1.e-14)
        num+=sum(value>=F-1.e-8)
    test=np.linalg.lstsq(np.c_[D,A]/s[:,None],z/s,rcond=None)[0]
    check=max(abs(test[-2:]-v));assert check<1.e-6
    return dict(key=key,body=body,kind=name,label=k,field=int(field),n=len(z),df=df,blocks=nights,selected=PSTAR,
          jitter=j,reference=med,scatter=np.std(z),s50=np.median(err),amp=amp,cos=v[0],sin=v[1],
          upper=amp+T95,F=F,p=ftest.sf(F,2,df),wild=(num+int(not exact))/(count+int(not exact)),exact=int(exact),
          sims=count,seed=seed,check=check,chi=stat)
def run(key,path,source,power):
    scans,t,cc=read(key,source)
    rows=[];moves=[]
    for side in ('B','A'):
        g=t if side=='B'else sorted([x for x in vf.rd(WIN/source/'visits.csv')if x['key']==key and x['body']=='A'],key=lambda x:float(x['day']))
        if not len(g):continue
        for label in ('g_clean','g_flux','rp_flux','bp_flux','sky','rim','shear','ac_rate','rp_untreated_contaminating','bp_untreated_contaminating','ipd','g_sigma'):
            for field in (False,True):
                r=diag(key,side,g,label,field,power)
                if r:rows.append(r)
    if len(scans)>=22:
        for label in ('g_clean','g_flux','g_med'):
            for r in motion(scans,t,label):moves.append(dict(key=key,**r))
    dest=WIN/path;dest.mkdir(exist_ok=True)
    if rows:vf.save(dest/f'flux_{key}.csv',rows)
    if moves:vf.save(dest/f'motion_{key}.csv',moves)
    print(key,len(rows),len(moves),[(r['label'],round(r['wild'],3),round(r['amp'],5))for r in rows if r['field']==0],flush=True)
if __name__=='__main__':
    tag,source,keys,power=sys.argv[1:5];k=keys.split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    run(k,tag,source,int(power))
