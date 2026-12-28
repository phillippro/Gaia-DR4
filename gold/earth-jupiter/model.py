"""Combine Gaia DR4 transits, Hipparcos 2 scans and CLS velocities. Times in Julian years from J2017.5."""
from pathlib import Path
import numpy as np, pandas as pd, json
from types import SimpleNamespace as NS
base=Path('../snowline/rv_feasibility')
frame=json.load(open('../../rv-accelerations/HipDR4/frame.json'))
pi=np.pi
yr=365.25
epoch=2451545+17.5*yr
mj=1047.35
AU=4740.47046  # m/s for an au per Julian year
def load():
    global stars,db,meta,absc,trans,vel,rvfit,sigs
    def tab(path):return pd.read_table(base/path,dtype={'name':str,'hostname':str,'dr4_source_id':str})
    stars=tab('results/targets.tsv')
    stars=stars[(stars.match=='pass')&(stars.kept_visits>=13)].set_index('name')
    stars=stars.join(pd.read_csv('../snowline/review_20261228/results/membership_719.csv',dtype={'name':str}).set_index('name')[['fe_c','in342']])
    db=pd.read_parquet('data/ref.parquet').set_index('name')
    meta=pd.concat([pd.read_csv(base/'inputs'/f'{k}.csv') for k in ['dr4','dr4more']]).set_index('source_id')
    absc=dict(tuple(pd.read_parquet('data/scans.parquet').groupby('source_id')))
    trans=dict(tuple(tab('inputs/transits.tsv').groupby('source_id')))
    vel=dict(tuple(tab('inputs/velocities.tsv.gz').drop_duplicates().groupby('name')))
    rvfit=pd.read_csv('data/cls.csv',dtype={'name':str}).set_index('name')
    sigs=dict(tuple(tab('inputs/signals.tsv').groupby('hostname')))
    motion=tab('inputs/motion.tsv').set_index('hip_id')
    stars['v_sys']=stars.hip.map(motion.radial_velocity).fillna(0)
    assert len(stars)==490 and db.iad_strict.all() and db.index.is_unique
    return list(stars.index)
def kepler(m,e):
    # Stable starter, even at high eccentricity.
    m=(m+pi)%(2*pi)-pi
    E=m+.85*e*np.sign(m)
    for _ in range(7): E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    return E
def orbit(t,p,e,w,tp):
    E=kepler(2*pi*(t-tp)/p,e)
    x=np.cos(E)-e;y=np.sqrt(1-e**2)*np.sin(E)
    return np.cos(w)*x-np.sin(w)*y,np.sin(w)*x+np.cos(w)*y, (np.cos(w)*x-np.sin(w)*y)/(1-e*np.cos(E))+e*np.cos(w)
def orth(x):
    u,s,v=np.linalg.svd(x,full_matrices=False)
    return u[:,s>max(s)*1e-10]
def resid(q,y):return y-q@(q.T@y)
def robust(x):return np.median(np.abs(x-np.median(x)))*1.4826
def observations(name,astrofactor=1,selection=None):
    row=stars.loc[name];sid=int(row.dr4_source_id); M=row.msun;pl=row.hgca_plx_mas
    h=db.loc[name]; d=meta.loc[sid]; g=trans[sid]; hip=absc[sid]
    assert h.source_id==sid and int(row.hip)==h.hip
    ra,de,rh,dh=np.deg2rad([d.ra,d.dec,h.ra,h.dec])
    da=rh-ra;den=np.sin(dh)*np.sin(de)+np.cos(dh)*np.cos(de)*np.cos(da)
    rad=206264806.247
    pos=rad*np.array([np.cos(dh)*np.sin(da),np.sin(dh)*np.cos(de)-np.cos(dh)*np.sin(de)*np.cos(da)])/den
    th,ph,sh,ch,yh,eh=hip[['t','pf','s','c','y','sig']].to_numpy().T
    s=np.cos(da)*sh-np.sin(dh)*np.sin(da)*ch
    c=np.sin(de)*np.sin(da)*sh+(np.sin(dh)*np.sin(de)*np.cos(da)+np.cos(de)*np.cos(dh))*ch
    U=np.array([[-np.cos(ra)*np.sin(de),-np.sin(ra)*np.sin(de),np.cos(de)],[np.sin(ra),-np.cos(ra),0]])
    f=frame['bright' if row.G<6 else 'faint' if row.G>8.5 else 'mid']
    b=pos-U@f['orientation_mas']; dbh=U@f['spin_masyr']
    yh=yh+s*(b[0]-dbh[0]*th)+c*(b[1]-dbh[1]*th)-ph*f['plx_offset']
    tg,psi,pg,yg,eg=g[['t_ast_yr','psi','plx_factor','ast_obs','ast_err']].to_numpy().T
    sg,cg=np.sin(psi),np.cos(psi)
    T=np.c_[sg,cg,pg,tg*sg,tg*cg,tg*tg*sg,tg*tg*cg,tg**3*sg,tg**3*cg]
    # Protect orbital arcs with a cubic at the isolated-transit clipping step.
    good=np.ones(len(g),bool)
    for _ in range(3):
        beta=np.linalg.lstsq(T[good]/eg[good,None],yg[good]/eg[good],rcond=None)[0]
        z=(yg-T@beta)/eg
        good=np.abs(z)<max(10,9*robust(z[good]))
    floor=.070 if row.G<6 else .035
    eg=np.hypot(eg,floor)
    ng=good.sum();nh=len(th)
    t,S,C,pf,y,err=np.vstack([np.c_[tg,sg,cg,pg,yg,eg][good],np.c_[th-26.25,s,c,ph,yh,np.hypot(eh,.6)]]).T
    # Rectilinear perspective expansion in the DR4 tangent plane.
    y+=t*row.v_sys*pl/(4.74047046*rad)*(t*(beta[3]*S+beta[4]*C)+pl*pf)
    H=np.zeros((len(t),9))
    H[:,:5]=np.c_[S,C,pf,S*t,C*t]
    H[ng:,5:]=np.c_[s,c,s*th,c*th]
    # Four Gaussian relative-frame nuisance parameters represented as pseudo-rows.
    H=np.vstack((H,np.c_[np.zeros((4,5)),np.eye(4)]))
    y=np.r_[y,np.zeros(4)];err=np.r_[err,1.,1.,.25,.25]*astrofactor
    t,S,C=[np.r_[a,np.zeros(4)] for a in [t,S,C]]
    r=vel[name]; tr=(r.jd.to_numpy()-epoch)/yr
    v=r.mnvel.to_numpy(); z=rvfit.loc[name]
    jit=np.array([z['jit_'+j] for j in r.tel])
    jit=np.where(np.isfinite(jit),np.maximum(2.,jit),3.)
    er=np.hypot(r.errvel.to_numpy(),jit)
    # A per-spectrograph offset, secular trend, and reported curvature.
    L=np.c_[pd.get_dummies(r.tel,dtype=float).to_numpy(),tr]
    if row.curved:L=np.c_[L,tr**2]
    planets=[]
    if name in sigs:
        for signal in sigs[name].itertuples():
            j=str(int(signal.pl_index));p=z['per'+j]/yr;tp=(z['tp'+j]-epoch)/yr;w=z['w'+j];e=z['e'+j]
            assert z['status'+j]==signal.status
            orb=(p,e,w,tp);X,Y,_=orbit(t,*orb);u=orbit(tr,*orb)[2]
            A=np.c_[S*X,C*X,S*Y,C*Y]
            target=signal.status in ('K','C') and 1<=signal.axis_med<8 and signal.mass_med<13
            if selection is not None:target=selection(signal)
            obj=NS(j=j,status=signal.status,orb=orb,a=signal.axis_med,ms=signal.mass_med,period=signal.per_med/yr,k=z['k'+j],X=X,Y=Y,u=u,A=A,lo=signal.axis_minus,hi=signal.axis_plus)
            if target: planets.append(obj)
            else:
                L=np.c_[L,u]
                if signal.status in ('K','C','S') and signal.axis_med>.3 and signal.mass_med>.05:H=np.c_[H,A]
    if row.rv_trend:
        H=np.c_[H,S*t**2,C*t**2]
    Lall=np.column_stack([L]+[x.u for x in planets])
    Hall=np.column_stack([H]+[x.A for x in planets])
    for _ in range(2):
        r1=resid(orth(Lall/er[:,None]),v/er)
        er*=np.maximum(1,np.abs(r1)/max(6,5*robust(r1)))
        r2=resid(orth(Hall/err[:,None]),y/err)
        err[:ng]*=np.maximum(1,np.abs(r2[:ng])/max(7,6*robust(r2[:ng])))
    er*=max(1,robust(r1));err[:ng]*=max(1,robust(r2[:ng]));err[ng:-4]*=max(1,robust(r2[ng:-4]))
    qa=orth(H/err[:,None]);qr=orth(L/er[:,None])
    ya=resid(qa,y/err);yrv=resid(qr,v/er)
    za=resid(orth(Hall/err[:,None]),y/err);zr=resid(orth(Lall/er[:,None]),v/er)
    early=((r.tel.isin(['k','j']))&(r.jd<2453371.5)).any() and row.G<8 and name not in '12661 130322 143761 179949 74156 28185 33636'.split()
    info=dict(name=name,hip=int(row.hip),source_id=sid,M=M,feh=row.fe_c,early=int(early),in342=int(row.in342),nr=len(v),ng=ng,nh=nh,clip=len(g)-ng,span=np.ptp(tr),G=row.G,cat=len(planets),rvscale=np.median(er),gscale=np.median(err[:ng]),plx=pl,stellar=int('S' in str(row.cls_codes)),trend=int(row.rv_trend),rv_rms=np.mean(zr**2)**.5,ast_rms=np.mean(za**2)**.5)
    return NS(**locals())
