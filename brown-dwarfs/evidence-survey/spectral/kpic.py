"""Predict the pre-CRIRES B minus A velocity measured with Keck/KPIC.
Wang et al. (2025), section 8.4, report one relative velocity, 710 +/- 100
m/s. The individual absolute RVs must not be used again. The two components
can have different gravitational, atmospheric, instrumental and line offsets.
Sensitivity cases integrate a Gaussian differential offset; the quoted-only
case is optimistic. Keep the orbital posteriors' original sky constraints.
"""
from union_future import *
from noise_post import quantile
from pathlib import Path
from scipy.special import ndtr
import csv,sys
ROOT=D/'kpic'
PROFILE=D.parent/'outputs'/'cd_profiles'
def epochs_k():
    a=read('kpic_epochs')
    t,u=[column([r for r in a if r['body']==c],'bjd_tdb') for c in ('A','B')]
    assert len(t)==3 and len(u)==40 and max(t)<min(u)
    return t,u
def inner(t,P,e,p,g):
    # Cross-check against the usual K cos(nu+omega) representation.
    beta=np.zeros_like(P)
    v=motion(t,np.c_[P,beta,e,p,beta],g,beta,beta,'E',True)
    m=(t[None]/P[:,None]+p[:,None])*TAU
    E=m.copy();a=e[:,None]
    for i in range(30):
        err=(E-a*np.sin(E)-m)/(1.-a*np.cos(E))
        E-=err
        if np.max(abs(err))<1.e-10:break
    assert np.max(abs(E-a*np.sin(E)-m))<1.e-9
    nu=np.arctan2(np.sqrt(1.-a*a)*np.sin(E),np.cos(E)-a)
    w=np.arctan2(-g[:,1],g[:,0])[:,None]
    test=np.linalg.norm(g,axis=1)[:,None]*(np.cos(nu+w)+a*np.cos(w))
    assert np.max(abs(v-test))<1.e-5
    return v.mean(axis=1)
def velocity(j,z,x,t0,t,u,im,xy):
    _,_,_,err=predict(j,z,x,t0,im,xy)
    a=np.column_stack([z[k] for k in ['east','north','ve','vn','plx','z','vz','mtot']])
    y,ll,el=kepler(np.r_[t,u,P0],a)
    assert min(ll)>-1.e80
    np.testing.assert_allclose(y[:,-1,2],a[:,6]*AU/(86400.*YR),rtol=1.e-7,atol=1.e-6)
    v=y[:,:-1,2];f=z['mb']/(MJ*z['mtot'])
    wide=(1.-f)*v[:,len(t):].mean(axis=1)+f*v[:,:len(t)].mean(axis=1)
    da,db=wide*0.,wide*0.
    if j&1:
        i=18 if j&2 else 11
        w=x[:,i+5]*TAU;ph=x[:,i+6]
        g=z['Ka'][:,None]*np.c_[np.cos(w),-np.sin(w)]
        da=inner(t-P0,z['Pa'],z['ea'],ph,g)
    if j&2:
        g=np.c_[z['g0'],z['g1']]
        db=inner(u-t0,z['Pb'],z['eb'],z['phiB']/TAU,g)
    ans=np.c_[wide,da,db,wide+db-da,z['aw'],z['ew'],z['z'],z['vz'],z['Pb'],z['Kb'],z['ms'],z['alphaB']]
    return ans,err
def block(tag,j,k,r,data,rep,limit):
    v=tag
    if tag.startswith('raw'):
        tr,_,obs,formal=data
        name,w,ln,_=entries(v,r,j,k,tr,obs,formal)
        path=F/(name+'.npz')
    else:
        v='rawsegSpline'
        name='%s_%s_%d_%d'%(tag,k,j,r)
        path=PROFILE/(name+'.npz')
        with np.load(path) as a:w=a['w'];ln=float(a['logz'])
        entry,=csv.DictReader(open(D/'profiles'/('orbit_'+name+'.csv')))
        assert abs(float(entry['logZ'])-ln)<1.e-7
    with np.load(path) as a:
        hdr=a['fields'];x=a['x'];y=a['y']
        if limit:
            sel=np.argsort(w)[-limit:];x=x[sel];y=y[sel];w=w[sel]/np.sum(w[sel])
    assert len(y)==len(w) and abs(1.-w.sum())<1.e-7
    t,u=epochs_k();im,xy=epochs(v)
    t0=data[0][0][0]
    out=[];verify=0.
    for i in range(0,len(w),1024):
        sl=slice(i,i+1024)
        z=dict(zip(hdr,y[sl].T))
        h,err=velocity(j,z,x[sl],t0,t,u,im,xy)
        out.append(h);verify=max(err,verify)
    state=np.vstack(out)
    assert np.isfinite(state).all()
    return state,w,ln,verify
# Some choices intentionally much narrower than realistic systematics.
# The wide differential sensitivity also covers line variability at B.
choices=[('quoted',0.,0.),('zero300',0.,300.),('zero500',0.,500.),('zero1000',0.,1000.),
         ('minus200',-200.,300.),('minus400',-400.,300.),('minus600',-600.,300.),
         ('cool500',-400.,500.),('plus400',400.,300.)]
def integrate(tag,r,limit=0):
    ROOT.mkdir(exist_ok=True)
    data=testdata(tag if tag.startswith('raw') else 'rawsegSpline')
    tests=names if not limit else ['broad']
    rows=[];check=[]
    for j in range(4):
        items=[]
        for k in tests:
            x,w,ln,err=block(tag,j,k,r,data,r,limit)
            check.append(dict(data=tag,j=j,rep=r,law=k,n=len(w),old=ln,error=err,ess=1./(w@w)))
            items.append((x,w,ln))
        z=np.array([s[2] for s in items]);initial=logsumexp(z)-np.log(len(z))
        matrix=np.vstack([s[0] for s in items])
        w=np.concatenate([np.exp(q)*s[1] for q,s in zip(z-logsumexp(z),items)])
        assert abs(w.sum()-1.)<1.e-8
        wide,da,db,y,a,e,d,vz,p,k,m,alpha=matrix.T
        for key,cen,sigma in choices:
            sd=np.hypot(100.,sigma)
            q=(710.-cen-y)/sd
            step=-.5*q**2-np.log(np.sqrt(2.*np.pi)*sd)
            fresh=np.log(np.maximum(1.e-300,w))+step
            ln=logsumexp(fresh)
            t=np.exp(fresh-ln)
            assert abs(1.-t.sum())<1.e-8
            row=dict(data=tag,rep=r,j=j,offset=key,mu=cen,sigma=sigma,old=initial,increment=ln,
                 updated=initial+ln,ess=1./(t@t),max_weight=t.max(),n=len(t),cdf=w@ndtr(q),
                 before_ess=1./(w@w),prior_P170=w@((p>150.)&(p<200.)),post_P170=t@((p>150.)&(p<200.)),
                 prior_alias=w@((p>104.)&(p<123.)),post_alias=t@((p>104.)&(p<123.)))
            for lab,h in [('wide',wide),('dA',da),('dB',db),('pred',y),('a',a),('e',e),('z',d),('vz',vz),
                          ('P',p),('K',k),('m',m),('alpha',alpha)]:
                # All offsets use the same prior. Keep a single prior
                # quantile cache per model, including the signs of da, db.
                if key=='quoted':
                    if lab=='wide':base={}
                    base[lab]=quantile(h,w)
                for name,h0 in [('pre',base[lab]),('post',quantile(h,t))]:
                    for suff,v in zip(['05','16','50','84','95'],h0):row[name+'_'+lab+suff]=v
            rows.append(row)
        print(tag,r,j,len(w),initial,round(rows[-2]['cdf'],3),min(a['ess'] for a in rows if a['j']==j),flush=True)
    if not limit:
        save('kpic/odds_%s_%d.csv'%(tag,r),rows)
        save('kpic/check_%s_%d.csv'%(tag,r),check)
    else:
        print('max imaging error',max(t['error'] for t in check),flush=True)
if __name__=='__main__':
    integrate(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 0)
