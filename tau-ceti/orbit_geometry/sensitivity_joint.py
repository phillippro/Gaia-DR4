"""Visit-level simulations for a common face-on track on the two missions."""
from envelope import *
from hipparcos import records,weighted,UP
from audit_geometry import direct
import sys
sys.path.insert(0,str(UP))
import study as st
import target_simulation as ts

N=10000
SEED=2026122606
M=64
grid=np.arange(3736,3969,4)/10.
P,S,PHI=[x.ravel() for x in np.meshgrid(grid,[-1.,1.],2.*np.pi*np.arange(M)/M,indexing='ij')]
assert len(P)==7552
def track(d,p,s,phi):
    x=phi[:,None]+s[:,None]*(2*np.pi*365.25*d.year_offset.values[None,:]/p[:,None])
    Y=np.cos(x)*d.east.values+np.sin(x)*d.north.values
    for j in [0,len(x)//3,len(x)-1]:
        check(Y[j],direct(d,p[j],1.,0. if s[j]<0 else np.pi,np.pi/2-phi[j],0.)[0])
    return Y

def samples(d,h,lg,lh,rng):
    star=st.tau_star()
    assert (star.g==d.group).all()
    q=np.linalg.qr(star.X)[0]
    M=np.eye(len(d))-q@q.T
    sign=np.random.default_rng(ts.SEED).choice([-1.,1.],(N,star.st.groups))
    noise={}
    checks={}
    for m,tag in enumerate(TAGS):
        e,z=ts.blocks(star,m,M,sign)
        bias=star.corr(st.coefs(m,'visits'))
        check(bias[0],star.y[:,m]-d[tag+'_y'].values)
        noise[tag]=(e+(bias[1:]-bias[0]))@lg.T
        checks[tag+'_min_eigenvalue']=float(z)
    sigma=h.sigma.values
    w=1./sigma
    q=np.linalg.qr(design(h)*w[:,None])[0]
    M=np.eye(len(h))-q@q.T
    z=M@(h.obs.values*w)
    r=z.copy()
    groups,idx=np.unique(h.group,return_inverse=True)
    checks['hip_min_eigenvalue']=1.
    for k in range(len(groups)):
        ix=np.flatnonzero(idx==k)
        v,U=np.linalg.eigh(M[np.ix_(ix,ix)])
        assert v.min()>0
        checks['hip_min_eigenvalue']=float(min(checks['hip_min_eigenvalue'],v.min()))
        r[ix]=U@((U.T@z[ix])/np.sqrt(v))
    sgn=rng.choice([-1.,1.],(N,len(groups)))
    noise['block']=(sgn[:,idx]*(r*sigma))@lh.T
    noise['formal']=(rng.normal(size=(N,len(h)))*sigma)@lh.T
    return noise,checks

def run():
    assert hashlib.sha256((R/'Detection_plan.md').read_bytes()).hexdigest()==(R/'Detection_plan.sha256').read_text().split()[0]
    d,_=get()
    h=records()
    L=operator(d,'base')
    H,hr,f=weighted(h,'group')
    rng=np.random.default_rng(SEED)
    noise,log=samples(d,h,L,H,rng)
    p=rng.uniform(grid[0],grid[-1],N)
    s=rng.choice([-1.,1.],N)
    phi=rng.uniform(0.,2*np.pi,N)
    G='Gaia';Hip='Hipparcos'
    types={TAGS[0]:G,TAGS[1]:G,'block':Hip,'formal':Hip}
    Z={G:track(d,P,S,PHI)@L.T,Hip:track(h,P,S,PHI)@H.T}
    truth={G:track(d,p,s,phi)@L.T,Hip:track(h,p,s,phi)@H.T}
    norm={k:(z*z).sum(1) for k,z in Z.items()}
    obs={TAGS[0]:d[TAGS[0]+'_held'].values,TAGS[1]:d[TAGS[1]+'_held'].values,'hip':hr}
    real=[]
    for a in (590.,350.):
        hh=a*norm[Hip]-2*Z[Hip]@hr
        for tag in TAGS:
            z=obs[tag]
            gg=a*norm[G]-2*Z[G]@z
            i=gg.argmin()
            check(rms(z-a*Z[G][i])**2,rms(z)**2+a*gg[i]/len(z))
            check(rms(hr-a*Z[Hip][i])**2,rms(hr)**2+a*hh[i]/len(hr))
            real.append(dict(tag=tag,alpha=a,grid=len(P),common=sum((gg<0)&(hh<0)),gaia=sum(gg<0),hip=sum(hh<0),
                chosen_P=P[i],chosen_sense=S[i],chosen_phase_rad=PHI[i],gaia_change=rms(z-a*Z[G][i])-rms(z),
                hip_change=a*hh[i]*f/len(h),selected_improves_both=int(max(gg[i],hh[i])<0)))
    save('detection_observed',real)
    output={}
    for first in range(0,N,64):
        sl=slice(first,min(first+64,N))
        train={k:r[sl]@Z[types[k]].T for k,r in noise.items()}
        signal={k:r[sl]@Z[k].T for k,r in truth.items()}
        for a in (590.,350.):
            for injected in (0,1):
                scores={};known={}
                for tag,kind in types.items():
                    # Delta of sum of squares divided by a positive common radius.
                    scores[tag]=a*norm[kind]-2*train[tag]
                    if injected:scores[tag]-=2*a*signal[kind]
                    q=noise[tag][sl];v=truth[kind][sl]
                    known[tag]=np.sum((2*q+a*v)*v,axis=1)>0.
                    if first==0:
                        u=q[0]+injected*a*v[0]
                        check(a*scores[tag][0,27],np.sum((u-a*Z[kind][27])**2)-np.sum(u*u))
                rows=np.arange(len(p[sl]))
                g0=scores[TAGS[0]]<0;g1=scores[TAGS[1]]<0
                for key in ('block','formal'):
                    ok=scores[key]<0
                    all_three=(ok&g0&g1).any(1)
                    for tag in TAGS:
                        v=scores[tag]
                        k=v.argmin(1)
                        joined=(ok&(v<0)).any(1)
                        pred=ok[rows,k]&(v[rows,k]<0)
                        assert np.all(~pred|joined) and np.all(~all_three|joined)
                        stats=dict(gaia=(v[rows,k]<0),hip=ok.any(1),any_both=joined,
                             gaia_selected_both=pred,all_three=all_three)
                        if injected:
                            stats.update(true_both=known[tag]&known[key],true_gaia=known[tag],true_hip=known[key],
                                true_all_three=known[TAGS[0]]&known[TAGS[1]]&known[key],
                                chosen_period_and_both=pred&(np.abs(P[k]/p[sl]-1)<.01))
                        match=(a,injected,key,tag)
                        if match not in output:output[match]={v:0 for v in stats}
                        for field,item in stats.items():output[match][field]+=int(item.sum())
        if first%2048==0:print('paired simulation rows',sl.stop,flush=True)
    y=pd.DataFrame([dict(alpha=a,injected=bool(inj),hip_noise=key,tag=tag,n=N,**stats)
               for (a,inj,key,tag),stats in output.items()])
    assert len(y)==16 and (y.all_three<=y.any_both).all() and (y.gaia_selected_both<=y.any_both).all()
    save('detection',y)
    log.update(seed=SEED,gaia_sign_seed=ts.SEED,train_seed=st.TRAIN_SEED,n=N,grid=len(P),
            epoch=META['reference_epoch_jd'],base_periods=len(grid),angle_count=M,senses=2,
            median_period=float(np.median(p)),sense_plus=int(sum(s>0)))
    (R/'detection_meta.json').write_text(json.dumps(log,indent=2)+'\n')
    print(pd.DataFrame(real).round(3).to_string(index=False))
    print(y.query("hip_noise=='block'").to_string(index=False))
if __name__=='__main__':run()
