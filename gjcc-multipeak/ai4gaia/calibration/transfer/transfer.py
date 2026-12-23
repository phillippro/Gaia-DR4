"""Compute conditional orbital information loss in alternative Gaia AL calibration models."""
import os
for var in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[var]='1'
from pathlib import Path
import sys, zipfile, json, gzip, csv, hashlib
import numpy as np
from gaiamock import dr4

DAYS=np.array([10.,63.,182.625,365.25,730.5,1095.75,1826.25,3652.5])
DRAWS=16
MAS=.20
SEED=268134
def field(d,k):
    return np.nan if d.get(k) is None else float(d[k])

def group_contrast(t,a,w):
    # Subtract the inverse-variance weighted mean separately in each scan group.
    start=np.r_[True,np.diff(t)*365.25>.3]
    idx=np.flatnonzero(start)
    mu=np.add.reduceat(a*w[:,None]**2,idx,axis=0)/np.add.reduceat(w*w,idx)[:,None]
    return a-mu[start.cumsum()-1]

def norm2(u):
    return np.einsum('ij,ij->j',u,u)
def one(d,rng,test):
    ep=d['epochs']; cat=d['metadata']; summ=d['summary']
    if len(ep['t_ast_yr'])<30 or np.ptp(ep['t_ast_yr'])<1: return None
    ii=np.argsort(ep['t_ast_yr'])
    t,p,pf,y,se=[np.asarray(ep[k],float)[ii] for k in ('t_ast_yr','psi','plx_factor','ast_obs','ast_err')]
    tid=np.asarray(ep['transit_id'],np.int64)[ii]
    sigma=se*summ['k']; w=1./sigma
    args=dr4.perspective_inputs({k:field(cat,k) for k in
        ['rv_used_in_astrometry','radial_velocity','radial_velocity_error','parallax','pmra','pmdec']})
    if args is not None:y-=dr4.perspective_correction(t,p,pf,**args)
    T=dr4.field_template(t,tid,field(cat,'bp_rp'))
    s=np.sin(p); c=np.cos(p)
    X=np.column_stack([s,c,pf,t*s,t*c])*w[:,None]
    Q,R=np.linalg.qr(X)
    assert np.min(np.abs(np.diag(R)))>1.e-9
    def residual(V):return V-Q@(Q.T@V)
    # Common orientations across periods, independent across stars.
    ci=rng.uniform(-1.,1.,DRAWS)
    om=rng.uniform(0,2*np.pi,DRAWS)
    ph=rng.uniform(0,2*np.pi,DRAWS)
    u=2*np.pi*365.25*t[:,None,None]/DAYS[None,:,None]+ph
    al=np.cos(u)*np.cos(p[:,None,None]-om)+np.sin(u)*ci*np.sin(p[:,None,None]-om)
    signal=MAS*al.reshape(len(t),-1)
    S=signal*w[:,None]
    B=residual(S)
    p5=norm2(B)
    assert np.all(p5>1.e-12)
    # Linear representation of gaiamock's template score, allowing an exact
    # selection update for every injected signal on top of the observed data.
    v=residual(group_contrast(t,T[:,None],w)[:,0]*w)
    nv=np.linalg.norm(v)
    v=v/nv if nv>1.e-10 else np.zeros_like(v)
    z0=dr4.template_score(t,p,pf,y,sigma,T)
    zi=z0+v@S
    assert np.isclose(z0,v@(y*w),atol=2e-6,rtol=1.e-8)
    if test:
        for j in (0,34,83,-1):
            ztrue=dr4.template_score(t,p,pf,y+signal[:,j],sigma,T)
            assert np.isclose(ztrue,zi[j],atol=2.e-6,rtol=1.e-8)
    on0=abs(z0)>=4
    oni=abs(zi)>=4
    def keep(D):
        # Profile out weighted nuisance columns orthogonalized to the 5p fit.
        U,r,_=np.linalg.svd(residual(D*w[:,None]),full_matrices=False)
        A=U[:,r>1.e-10]
        k=1.-norm2(A.T@B)/p5
        assert np.min(k)>-1.e-7 and np.max(k)<1.0000001
        return np.clip(k,0.,1.)
    kT=keep(T[:,None])
    # Illustrative annual bins, not mission processing intervals.
    field_id=(tid>>15)&1
    season=np.floor(t+2.75).astype(int)
    assert np.min(season)>=0 and np.max(season)<=5
    both=np.eye(12)[2*season+field_id]
    signs=np.eye(6)[season]*(1.-2.*field_id[:,None])
    diff=group_contrast(t,signs,w)
    # Use the selected nuisance model conditional on each actual design.
    # The selection itself is not a linear measurement transformation.
    power=np.array([p5/norm2(S), np.where(on0,kT,1.),np.where(oni,kT,1.),kT,
                    keep(both),keep(signs),keep(diff)]).reshape(-1,len(DAYS),DRAWS)
    return power, on0, oni.reshape(len(DAYS),DRAWS), len(t), summ['G'],summ['region']

def main(archive):
    rng=np.random.default_rng(SEED)
    with zipfile.ZipFile(archive) as z:
        raw=z.read('gjcc06/v06/external/field/SB.json.gz')
    print('Input SHA256',hashlib.sha256(raw).hexdigest(),flush=True)
    data=json.loads(gzip.decompress(raw))
    out=[]
    for i,key in enumerate(sorted(data,key=int)):
        row=one(data[key],rng,i%100==0)
        if row is not None: out.append(row)
        if i%1000==0:print('Processed',i,flush=True)
    power,on0,oni,n,G,region=map(np.asarray,zip(*out))
    assert power.shape==(6244,7,len(DAYS),DRAWS) and len(np.unique(region))==12
    print('stars, transits, observed template selections, trial count',len(n),n.sum(),on0.sum(),oni.size)
    names=['five_parameter_over_raw','template_frozen','template_reselected','template_always',
           'annual_fov_independent','annual_fov_signed','annual_fov_group_centered']
    masks={'all':np.ones(len(n),bool),'observed_template':on0,'G_lt12':G<12,'G_ge14':G>=14,
           '30_to_49':n<50,'100_plus':n>=100}
    with open('power.csv','w',newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow(['subset','n_stars','period_days','model','p01_pct','p05_pct',
                         'median_pct','mean_pct','pct_lost_gt10','pct_lost_gt25'])
        for tag,mask in masks.items():
            x=power[mask]
            for j,period in enumerate(DAYS):
                for k,name in enumerate(names):
                    z=x[:,k,j,:]
                    stats=[*np.percentile(z,[1.,5.,50.]),z.mean(),(z<.9).mean(),(z<.75).mean()]
                    writer.writerow([tag,mask.sum(),period,name,*['%.7f'%(100*s) for s in stats]])
    with open('selection.csv','w',newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow(['period_days','trials','initially_selected','after_injection','off_to_on','on_to_off'])
        for j,period in enumerate(DAYS):
            a=np.broadcast_to(on0[:,None],oni[:,j,:].shape); b=oni[:,j,:]
            writer.writerow([period,a.size,a.sum(),b.sum(),(~a&b).sum(),(a&~b).sum()])
if __name__=='__main__':main(Path(sys.argv[1]))
