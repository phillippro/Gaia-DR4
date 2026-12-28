"""Gaia-only host census. Units: years around J2017.5, mas, solar and Jupiter masses."""
from reduce import csvread,write,R
import numpy as np, math, csv, gzip, collections, time, sys
from pathlib import Path
from math import pi
from scipy.special import ndtr
RAW=Path('raw')
SEED=12282026
MASS=np.array([1.,3.,5.,10.,13.,20.])
PER=np.array([1.,2.,4.,8.])
NREP=128
NBOOT=1999
JUP=0.000954588
def samples():
    rows=csvread('../results/host_screen.csv')
    planets={r['pl_name']:r for r in csvread('raw/nea.csv')}
    gaia={r['source_id']:r for i in (0,85,170,255) for r in csvread('raw/gaia%d.csv'%i)}
    assert len(gaia)==len(rows)==303
    angles=collections.defaultdict(list)
    for r in csvread('../results/angle_measurements.csv'):
        angles[r['host']].append(r)
    out=[]
    for r in rows:
        h=r['host'];sid=r['source_id']; g=gaia[sid]
        name=min(r['obliquity_planets'].split(' | '),key=lambda n:float(planets[n]['pl_orbper']))
        p=planets[name]
        assert p['hostname']==h and (not p['gaia_dr4_id'] or p['gaia_dr4_id'].endswith(sid))
        # Use planet-specific TEPCat entries in multi-planet systems.
        def priority(a):
            if a['catalogue']=='NASA PS':return a['object']==name
            if a['object'][-1] in 'bcdefgh' and a['object'][-2].isdigit():return a['object'][-1]==name[-1]
            if a['object'][-2:] in ['_b','_c','_d','_e','_f']:return a['object'][-1]==name[-1]
            return True
        records=[a for a in angles[h] if priority(a) and a['lambda_deg'] and a['plus_lambda'] and a['minus_lambda']]
        lam=err=prob=np.nan; ref=''; source=''
        if records:
            a=min(records,key=lambda z:(z['catalogue']=='NASA PS',float(z['plus_lambda'])+float(z['minus_lambda'])))
            lam=(float(a['lambda_deg'])+180)%360-180;err=(float(a['plus_lambda'])+float(a['minus_lambda']))/2
            ref=a['reference'];source=a['catalogue']
            if err>0:prob=1-sum(ndtr((360*k+30-lam)/err)-ndtr((360*k-30-lam)/err) for k in range(-4,5))
        ms=float(p['st_mass']);rad=float(p['st_rad']);period=float(p['pl_orbper'])
        ar=(ms*(period/365.25)**2)**(1/3)*215.032/rad
        mi=float(p['pl_bmassj'] or 'nan')
        dist=float(p['sy_dist'])
        out.append(dict(host=h,source_id=sid,planet=name,period_d=period,mass_in_mj=mi,mass_source=p['pl_bmassprov'],
           radius_in_rj=float(p['pl_radj']),star_msun=ms,star_rsun=rad,teff=float(p['st_teff']),a_Rstar=ar,
           dist_pc=dist,G=float(g['phot_g_mean_mag']),Nstar=int(p['sy_snum']),Nplan=int(p['sy_pnum']),
           gaia_plx=float(g['parallax'] or 'nan'),plx_err=float(g['parallax_error'] or 'nan'),ruwe=float(g['ruwe'] or 'nan'),
           ipd_multi=float(g['ipd_frac_multi_peak'] or 'nan'),ipd_odd=float(g['ipd_frac_odd_win'] or 'nan'),
           lambda_deg=round(lam,4),err_deg=err,prob_abs_lambda_gt30=prob,angle_source=source,angle_ref=ref,
           angle_ok=int(np.isfinite(prob) and err<=30 and h!='TOI-4504'),multiple_measured=int('|' in r['obliquity_planets'])))
    return out
def epochs():
    data=collections.defaultdict(list)
    with gzip.open(R/'transits.csv.gz','rt')as f:
        rd=csv.reader(f);next(rd)
        for r in rd:data[r[0]].append([float(x) for x in r[2:]])
    return {s:np.array(l) for s,l in data.items()}
def setup(x,clean=False):
    t,E,N,pf,y,s,nc,m,b,g=x.T
    sig=np.hypot(s,.04)
    D=np.column_stack([E,N,E*t,N*t,pf])
    def fit(ok):
        return np.linalg.lstsq(D[ok]/sig[ok,None],y[ok]/sig[ok],rcond=None)[0]
    ok=np.ones(len(t),bool)
    if clean:ok&=(b+m+g==0)
    for _ in range(2):
        if ok.sum()<18:return None
        z=(y-D@fit(ok))/sig
        sc=1.4826*np.median(abs(z[ok]-np.median(z[ok])))
        ok&=(abs(z)<8*max(1.,sc))
    if ok.sum()<18:return None
    coef=fit(ok)
    t,E,N,pf,y,s,nc,m,b,g=x[ok].T
    return t,E,N,pf,y,sig[ok],coef
def basis(a):
    return np.linalg.qr(a,mode='reduced')[0]
def project(q,a):return a-q@(q.T@a)
def system(st,x,clean=False,harm=True):
    obj=setup(x,clean)
    if not obj:return
    t,E,N,pf,y,s,coef=obj
    u=np.column_stack([E,N]);phi=np.arctan2(E,N)
    d=np.column_stack([E,N,E*t,N*t,pf])
    if harm:d=np.column_stack([d,np.sin(3*phi),np.cos(3*phi)])
    q=basis(d/s[:,None]);z=project(q,y/s)
    a=u*t[:,None]**2/2/s[:,None]
    qa=basis(project(q,a))
    acc=np.linalg.lstsq(project(q,a),z,rcond=None)[0]
    pmin=max(0.6,5*st['period_d']/365.25)
    per=1/np.linspace(.1,1/pmin,76)
    # Include finer sampling for long-period solutions and the edges.
    per=np.unique(np.r_[per,np.geomspace(max(3,pmin),10,12)])
    W=t[None,:]*2*pi/per[:,None]
    V=np.concatenate([u[None,:,:]*f[:,:,None] for f in (np.cos(W),np.sin(W))],axis=2)/s[None,:,None]
    A=V-q@(q.T@V)
    Q=basis(A)
    qq=np.column_stack([q,qa]);Q2=basis(A-qa@(qa.T@A))
    ids=np.cumsum(np.r_[0,np.diff(t)>1/365.25])
    return dict(t=t,E=E,N=N,z=z,s=s,coef=coef,q=q,qa=qa,acc=acc,per=per,A=A,Q=Q,qq=qq,Q2=Q2,ids=ids)
def power(o,y,extra=False):
    n=len(o['z']);q=o['qq'] if extra else o['q'];B=o['Q2'] if extra else o['Q']
    if y.ndim==1:y=y[:,None]
    y=project(q,y)
    J=B.transpose(0,2,1).reshape(-1,n)@y
    J=np.einsum('ijk,ijk->ik',J.reshape(-1,4,y.shape[1]),J.reshape(-1,4,y.shape[1]),optimize=False)
    den=np.einsum('ij,ij->j',y,y)
    idx=J.argmax(0);best=J[idx,np.arange(len(idx))]/den
    a=((o['qa'].T@y)**2).sum(0)/den
    return best,idx,a
def wild(o,rng,size,extra=False,res=None):
    if res is None:res=o['z']
    q=o['qq'] if extra else o['q']
    ids=o['ids'];v=project(q,res)/np.sqrt(np.maximum(.1,1-(q*q).sum(1)))
    signs=rng.integers(0,2,size=(ids[-1]+1,size),dtype='int8')*2-1
    return v[:,None]*signs[ids]
def pvalue(val,null):return (1+np.sum(null>=val))/(1+len(null))
def injections(o,st,rng,crit,res,exclude_annual=False):
    # One independent set per period bin, paired across masses.
    N=NREP*len(PER)
    P=np.repeat(PER,NREP)*2**rng.uniform(-.5,.5,N)
    e=rng.uniform(0,.7,N)
    ci=rng.uniform(-1,1,N)
    w,node,mu=rng.uniform(0,2*pi,(3,N))
    M=2*pi*o['t'][:,None]/P+mu
    H=M.copy()
    for _ in range(9):H-=(H-e*np.sin(H)-M)/(1-e*np.cos(H))
    xx=np.cos(H)-e;yy=np.sin(H)*np.sqrt(1-e**2)
    X=xx*np.cos(w)-yy*np.sin(w);Y=ci*(xx*np.sin(w)+yy*np.cos(w))
    sky=(o['E'][:,None]*(X*np.cos(node)-Y*np.sin(node))+o['N'][:,None]*(X*np.sin(node)+Y*np.cos(node)))/o['s'][:,None]
    m=MASS[:,None]*JUP
    amplitude=1000/st['dist_pc']*m*(P/(st['star_msun']+m))**(2/3)
    noise=wild(o,rng,N,res=res)
    ii=[];status=[];recover=[]
    for j,mass in enumerate(MASS):
        score,ix,aa=power(o,sky*amplitude[j]+noise)
        hit=score>crit
        if exclude_annual:hit&=(o['per'][ix]<.85)|(o['per'][ix]>1.15)
        rec=hit&(np.abs(np.log(o['per'][ix]/P))<=np.log(1.25))
        status.append(hit);recover.append(rec)
        for l,p in enumerate(PER):
            sl=slice(l*NREP,(l+1)*NREP)
            valid=P[sl]*365.25>=5*st['period_d']
            ii.append(dict(host=st['host'],mass_mj=mass,period_center_yr=p,n=int(valid.sum()),
                flagged=int((hit[sl]&valid).sum()),period_recovered=int((rec[sl]&valid).sum())))
    sel=(P*365.25>=5*st['period_d'])&(P>=2**.5)&(P<2**2.5)
    def stat(x):return np.mean(x) if x.size else np.nan
    return ii,dict(eff5=stat(np.array(status)[2,sel]),eff10=stat(np.array(status)[3,sel]),
        eff13=stat(np.array(status)[4,sel]),rec10=stat(np.array(recover)[3,sel]),
        eff20=stat(np.array(status)[5,sel]),noise_flag=float((power(o,noise)[0]>crit).mean()))
def scan(st,x,j,nboot=NBOOT,inject=True):
    rng=np.random.default_rng(SEED+j)
    o=system(st,x);z=o['z'];t=o['t'];idx=o['ids']
    val,k,acc=[v[0] for v in power(o,z)];val2,k2,_=[v[0] for v in power(o,z,True)]
    sims,_,sa=power(o,wild(o,rng,nboot))
    sb,_,_=power(o,wild(o,rng,nboot,True),True)
    p=pvalue(val,sims); p2=pvalue(val2,sb);pa=pvalue(acc,sa)
    crit=np.sort(sims)[int(.99*(1+nboot))-1]
    B=o['A'][k];pars=np.linalg.lstsq(B,z,rcond=None)[0]
    sem=np.linalg.svd(pars.reshape(2,2),compute_uv=False)[0]
    y0=z-B@pars if p<=.01 else z
    s5=o['coef']
    change=np.nan
    o0=system(st,x,harm=False)
    v0,k0,_=[v[0] for v in power(o0,o0['z'])]
    clean=system(st,x,clean=True)
    if clean:change=power(clean,clean['z'])[0][0]
    n=len(t)
    info=dict(N=n,span_yr=np.ptp(t),groups=idx[-1]+1,outlier_n=len(x)-n,
        flagged_fraction=np.mean(x[:,7:9].sum(1)>0),gate4_fraction=np.mean(x[:,9]>0),
        fit_plx=s5[4],pmra=s5[2],pmdec=s5[3],rms_mas=np.mean((z*o['s'])**2)**.5,
        acc_masyr2=np.linalg.norm(o['acc']),acc_p=pa,search_p=p,period_yr=o['per'][k],
        circ_alpha_mas=sem,circ_scale_mj=sem*st['dist_pc']/1000*(st['star_msun']/o['per'][k])**(2/3)/JUP,
        score=val,crit=crit,noharm_score=v0,unflagged_score=change,
        beyond_acc_p=p2,beyond_acc_Pyr=o['per'][k2],beyond_acc_score=val2)
    if not inject:return info,[]
    rows,eff=injections(o,st,rng,crit,y0)
    return dict(**info,**eff),rows
def main():
    stars=samples();data=epochs();write(R/'sample.csv',stars)
    print('measurements',sum(r['angle_ok'] for r in stars),'missing',[(r['host'],r['planet'])for r in stars if not np.isfinite(r['lambda_deg'])],flush=True)
    start=time.time();rows=[];trials=[]
    for j,s in enumerate(stars):
        info,sens=scan(s,data[s['source_id']],j)
        rows.append(dict(**s,**info));trials+=sens
        if j%25==0 or info['search_p']<=.01:print(j,s['host'],round(info['period_yr'],2),info['search_p'],info['acc_p'],info['beyond_acc_p'],round(time.time()-start,1),flush=True)
        if j%50==0:write(R/'progress.csv',rows)
    write(R/'census.csv',rows);write(R/'injections.csv',trials)
    (R/'progress.csv').unlink(missing_ok=True)
if __name__=='__main__':main()
