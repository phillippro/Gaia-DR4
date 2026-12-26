"""Physical examples, velocity phases and CCD refits in the wider period check."""
from band_check import *
from refit_ccd import pixel_refit,Epochs,UP
from audit_geometry import direct

def disk(info,p):
    t,H,y,w,_,_=info
    phase=(2*np.pi/p)*(t-st.EPOCH)
    A=np.c_[H,np.cos(phase),np.sin(phase)]
    c,s=np.linalg.lstsq(w[:,None]*A,y*w,rcond=None)[0][-2:]
    return c,s

def read_disks():
    v=read('velocities')
    a=read('band_rv')
    x=a.query("case=='standard'").copy().sort_values('days').reset_index(drop=True)
    rng=np.random.default_rng(rv_band.BASE)
    setups={k:rv_band.prepare(v,k,rng) for k in a['case'].unique()}
    x['cosine'],x['sine']=np.array([disk(setups['standard'],p) for p in x.days]).T
    x['K95_max']=a.groupby('days').K95.max().values
    x['inradius']=x.radius-x.K
    check(np.hypot(x.cosine,x.sine),x.K)
    check(x.days,RANGE)
    q=read('rv_disks').query("case=='standard'")
    check(x[x.days.isin(q.days)][['cosine','sine','radius','K95']],q[['cosine','sine','radius','K95']])
    save('band_disks',x)
    return x.set_index('days'),setups

def rv_centre(d,r,a,p,row):
    # Fix phase and amplitude to the Lick best point. A change of node
    # rotates the sky-plane motion. Explore both inclinations and 720 nodes.
    u=np.arctan2(-row.sine,row.cosine)
    i=np.arcsin(row.K*p*KFACTOR/a)
    nodes=np.arange(720)*np.pi/360.
    L=operator(d,'base')
    best=np.inf
    for rad in [i,np.pi-i]:
        D=np.stack([direct(d,p,a,rad,o,u)[0] for o in [0.,np.pi/2]],axis=1)
        z=r[:,None]-L@D@np.array([np.cos(nodes),np.sin(nodes)])
        cost=np.mean(z*z,axis=0)
        j=np.argmin(cost)
        if cost[j]<best:
            best=cost[j]
            example=dict(days=p,alpha=a,i_deg=np.rad2deg(rad),node_deg=np.rad2deg(nodes[j]),u_deg=np.rad2deg(u)%360.,K=row.K)
    q=example
    v=wave(d,p)[0]@projected(q['i_deg'],q['node_deg'],q['u_deg'])*a
    check(rms(r-L@v),np.sqrt(best))
    return q

def main():
    lock()
    d,c=get()
    s=st.tau_star()
    h=records()
    obs=Epochs(UP/'mirror/esa_tau.csv')
    check(obs.h,s.X)
    rv,sets=read_disks()
    unif=read('ccd_bound').set_index('nuisance').rms_per_uas
    k0=[]
    for k in TAGS:
        r=d[k+'_held'].values
        g=Geometry(d,'base',RANGE)
        for a in [590.,350.]:
            df=evaluate(g,r,a,[0.])[0.]
            j=df.loc[df.upper.idxmin()]
            i,o,u=angles(SimpleNamespace(**dict(j,alpha=a)))
            k0.append(dict(tag=k,alpha=a,days=j.days,i_deg=i,node_deg=o,u_deg=u,K=0.,
                        low=df.low.min(),high=j.upper))
    save('band_faceon',k0)
    cases=[]
    for code,z in [('fixed5',read('band_gaia')),('face_on',pd.DataFrame(k0)),('common',read('band_common'))]:
        for t in z.itertuples():
            cases.append((code,t.tag,t.days,t.alpha,t.i_deg,t.node_deg,t.u_deg,t.K))
    nom=read('band_gaia')
    for row in nom[nom.tag.isin(TAGS)].itertuples():
        day=row.days
        item=rv_centre(d,d[row.tag+'_held'].values,row.alpha,day,rv.loc[day])
        cases.append(('rv_centre',row.tag,day,row.alpha,item['i_deg'],item['node_deg'],item['u_deg'],item['K']))
    q=read('band_joint_example').iloc[0]
    cases.append(('joint7','both_external',q.days,350.,q.i_deg,q.node_deg,q.u_deg,q.K))
    tests=[];velocities=[]
    for code,tag,p,a,i,o,u,K in cases:
        co=projected(i,o,u)*a
        vg=wave(d,p)[0]@co
        vh=wave(h,p)[0]@co
        check(a*np.sin(np.deg2rad(i))/(p*KFACTOR),K)
        rec=dict(case=code,tag=tag,days=p,alpha=a,i_deg=i,node_deg=o,u_deg=u,K=K)
        base=rec.copy()
        for name,info in sets.items():
            raw=rv_band.bounds(info,p)
            x,y=disk(info,p)
            check(np.hypot(x,y),raw['K'])
            est=K*np.exp(-1j*np.deg2rad(u))
            dist=min(abs(est-sign*(x+1j*y)) for sign in (-1,1))
            R=raw['radius']
            if code=='rv_centre' and name=='standard':check(dist,0.)
            velocities.append(dict(**base,analysis=name,cosine=x,sine=y,K95=raw['K95'],radius=R,
                 distance=dist,inside=dist<=R+1.e-9))
            if name=='standard':
                rec.update(standard_K95=raw['K95'],distance=dist,radius=R,inside=dist<=R+1.e-9)
        rec.update(hip_change=score(h,'group',vh)-score(h,'group',0.),
                   hip_chi2_change=score(h,'global',vh)-score(h,'global',0.))
        # Re-evaluate at every retained CCD for the trial, before the training fit.
        b=np.deg2rad(u)+2*np.pi*Y*obs.t/p
        e=a*(np.sin(np.deg2rad(o))*np.cos(b)+np.cos(np.deg2rad(o))*np.cos(np.deg2rad(i))*np.sin(b))
        n=a*(np.cos(np.deg2rad(o))*np.cos(b)-np.sin(np.deg2rad(o))*np.cos(np.deg2rad(i))*np.sin(b))
        motion=obs.x[:,:,0]*e+obs.x[:,:,1]*n
        for k in MODES:
            m,y,X=residual(s,k)
            e=held(s,m,y-vg,X)
            ref=rms(d[k+'_held'].values)
            mode='freeAL' if k.endswith('freeAL') else 'base'
            check(e,d[k+'_held'].values-operator(d,mode)@vg)
            q=rms(pixel_refit(obs,X,motion,s.corr(st.coefs(m,'visits')[0]),st.METHODS[m]))
            assert abs(q-rms(e))<=unif[mode]*a*GRID[0]/RANGE[0]+1.e-6
            rec[k]=rms(e)-ref;rec[k+'_ccd']=q-ref
            if k==tag and code in ['fixed5','face_on']:
                t=nom if code=='fixed5' else pd.DataFrame(k0)
                check(rms(e),t[(t.tag==k)&(t.alpha==a)].high.iloc[0])
        tests.append(rec)
    save('band_examples',tests)
    save('band_velocities',velocities)
    cols=['case','tag','days','alpha','K','standard_K95','inside','hip_change']+MODES
    print(pd.DataFrame(tests)[cols].round(4).to_string(index=False))

if __name__=='__main__':main()
