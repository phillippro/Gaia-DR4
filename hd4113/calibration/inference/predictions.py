"""Posterior predictions. This module never substitutes predictions for observations."""
import sys,json,csv
import numpy as np
from astropy.time import Time
from setup_fit import FITS,OUTPUT,WORK,ROOT,JD,H2,K1,K15,J3,relative,make,DATES,XY
from model import REFERENCE,MASS_RATIO
from predictive import orbit
sys.path.insert(0,str(ROOT/'dynamics'))
from secular import take
from orbits import barycentric

PAPER=WORK/'paper'
LEVELS=[.025,.16,.50,.84,.975]
def q(v):
    return np.quantile(v,LEVELS,axis=0).tolist()
def read(case='main'):
    folder=FITS/case
    with np.load(folder/'joint_draws.npz') as f:d={k:f[k] for k in f.files}
    n=len(d['P_b'])
    assert n%24==0 and all(len(v)==n and np.isfinite(v).all() for v in d.values())
    d['chain']=np.repeat(np.arange(24),n//24);d['step']=np.tile(np.arange(n//24)*20,24)
    return d

def table(path,rows):
    with path.open('w') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def jd(date):
    return float(Time(date,scale='utc').tdb.jd)
def stats(case):
    return json.loads((FITS/case/'summary.json').read_text())
def en(d,t):
    # Outer Jacobi relative vector minus the host's inner reflex motion.
    t=np.atleast_1d(t)
    b=orbit(d,'b',t)[0];c=orbit(d,'C',t)[0]
    f=d['m_b']/(d['star']*MASS_RATIO+d['m_b'])
    z=(c-b*f[:,None])*d['parallax'][:,None]
    return np.stack([z.imag,z.real],axis=-1)
def pa(p):return np.rad2deg(np.arctan2(p[...,0],p[...,1]))%360
def rho(p):return np.linalg.norm(p,axis=-1)
def verify(d,t):
    part=take(d,slice(None,None,110))
    r=barycentric(part,np.atleast_1d(t))
    p=(r[:,:,2,:2]-r[:,:,0,:2])[:,:,::-1]*part['parallax'][:,None,None]
    np.testing.assert_allclose(p,en(part,t),atol=2.e-6,rtol=0.)
def directional(d):
    # Semi-major axis of the primary's reflex orbit in microarcseconds.
    b=1.e3*d['parallax']*d['a_b']*d['m_b']/(d['star']*MASS_RATIO+d['m_b'])
    i=d['i_b'];I=d['mutual']
    return dict(alpha_uas=q(b),projected_uas=q(b*np.sin(np.deg2rad(i))),inner_pericenter=q(d['a_b']*(1-d['e_b'])),
          outer_pericenter=q(d['a_C']*(1-d['e_C'])),mutual_above_90=np.mean(I>90),
          near_coplanar_20=np.mean((I<20)|(I>160)),C_i_below_90=np.mean(d['i_C']<90),
          b_i_above_90=np.mean(i>90),b_i_below_20=np.mean(i<20),b_q99=float(np.quantile(d['m_b'],.99)))
def compare_image(d,options):
    names,t,xy,C=relative(**options)
    verify(d,t)
    sim=en(d,t)
    diff=xy-sim
    center=np.mean(diff,axis=0).ravel()
    V=C+np.cov(diff.reshape(len(diff),-1).T)
    out=dict(d2=float(center@np.linalg.solve(V,center)),ndim=len(center),rows=[])
    for j,name in enumerate(names):
        p=sim[:,j]
        qr=q(rho(p));qa=q(pa(p))
        measured=xy[j]
        angle=pa(measured)
        r=rho(measured)
        S=slice(j*2,j*2+2)
        tangent=np.array([measured[1],-measured[0]])/r
        st=(tangent@C[S,S]@tangent)**.5
        sr=((measured/r)@C[S,S]@(measured/r))**.5
        da=angle-pa(p)
        rdiff=r-rho(p)
        out['rows'].append(dict(epoch=name,jd=t[j],observed=measured.tolist(),rho=r,sig_rho=sr,pa=angle,sig_pa=np.rad2deg(st/r),
            en_model=q(p),rho_model=qr,angle_model=qa,residual_en=q(measured-p),pa_z=da.mean()/np.hypot(da.std(ddof=1),np.rad2deg(st/r)),
            rho_z=rdiff.mean()/np.hypot(rdiff.std(ddof=1),sr),d2=center[S]@np.linalg.solve(V[S,S],center[S])))
    return out

def hip_test(d):
    # Never condition on the withheld IAD in the no-Hipparcos prediction.
    m=make('main'); h=m.rows[m.rows[:,1]==2]
    assert len(h)==97
    X=h[:,11:]
    residual=[]
    for i in range(0,len(d['star']),384):
        part=take(d,slice(i,i+384))
        star=barycentric(part,h[:,0])[:,:,0,:2][:,:,::-1]*part['parallax'][:,None,None]
        pars=np.stack([part[k] for k in ['east','north','pmra','pmdec','parallax']],axis=1)
        pars[:,:4]-=REFERENCE[:4]
        residual.append(h[:,2]-pars@h[:,5:10].T-np.einsum('ijk,jk->ij',star,h[:,5:7]))
    r=np.vstack(residual)
    tangent=np.array([XY[0,1],-XY[0,0]])/np.linalg.norm(XY[0])
    out={}
    for sigma,orb in [(0.,0.),(1.25,0.),(2.16,0.),(2.16,1.)]:
        C=np.diag(h[:,3]**2+sigma**2)+(h[None,:,4]==h[:,None,4])*orb**2
        W=np.linalg.solve(C,X).T
        V=np.linalg.inv(W@X)
        projection=V[:2]@W
        E=r@projection.T
        total=V[:2,:2]+np.diag(m.sd[:2]**2)+np.cov(E.T)
        z=E@tangent
        out[f'{sigma}_{orb}']=dict(median_offset=q(E),tangent_offset=q(z),tangent_sigma=(tangent@total@tangent)**.5,
            z=z.mean()/(tangent@total@tangent)**.5,d2=E.mean(0)@np.linalg.solve(total,E.mean(0)),combined_cov=total.tolist())
    return out

def ephemeris(d):
    dates=['2024-11-17','2025-09-11','2026-12-24','2027-07-15','2027-08-15','2027-09-15','2027-09-29',
           '2027-10-15','2027-11-15','2027-12-15','2028-07-15','2028-09-15','2028-11-15','2029-09-15','2030-09-15','2032-09-15']
    t=np.array([jd(day+'T05:00:00') for day in dates])
    verify(d,t)
    p=en(d,t)
    states=barycentric(d,t)
    delta=(states[:,:,2,5]-states[:,:,0,5])*4.740470463533348
    out=[]
    for j,date in enumerate(dates):
        a=p[:,j]
        row=dict(utc=date+'T05:00:00',jd_tdb=t[j])
        for key,v in [('east_mas',a[:,0]),('north_mas',a[:,1]),('rho_mas',rho(a)),('pa_deg',pa(a)),('C_minus_A_orbital_kms',delta[:,j])]:
            for pct,num in zip(['p025','p16','p50','p84','p975'],q(v)):row[key+'_'+pct]=round(num,6)
        row['east_north_r']=np.corrcoef(a.T)[0,1]
        out.append(row)
    return out
def rv_inventory(m):
    from joint import load_rv
    import model
    groups,_=load_rv(model.ROOT)
    out=[]
    epochs=[]
    for j,(name,data) in enumerate(groups.items()):
        t,v,s=data.T
        row=dict(era=name,n=len(t),jd_min=t.min(),jd_max=t.max(),
          start=Time(t.min(),format='jd',scale='tdb').isot[:10],end=Time(t.max(),format='jd',scale='tdb').isot[:10],
          median_sigma_mps=float(np.median(s)),distinct_nights=len(np.unique(t.astype(int))),last_pre_2022=int((t<2459580.5).sum()))
        out.append(row)
        epochs.extend([(x,j) for x in t])
    assert len(epochs)==len(set(k for k,j in epochs))==221
    assert all(len(v)==m.meta['n_rv'][k] for k,v in groups.items())
    return out
def full_summary(case):
    d=read(case)
    report=dict(direction=directional(d))
    report['new']=compare_image(d,dict(gravity=[]))
    report['published']=compare_image(d,dict(sphere=[],gravity=[],published=[0,1]))
    report['held_out']=compare_image(d,dict(sphere=[K15,K1,J3],gravity=[]))
    report['gravity']=compare_image(d,dict(sphere=[],gr_ind=0,gr_common=0))
    # The astrometric change across the GRAVITY pair is almost independent
    # of the absolute offset common to both nights.
    shift=np.diff(en(d,DATES),axis=1)[:,0];meas=XY[1]-XY[0]
    for floor in [0.,.10]:
        _,_,_,C=relative(sphere=[],gr_ind=floor,gr_common=.10)
        A=np.c_[-np.eye(2),np.eye(2)]
        V=A@C@A.T+np.cov(shift.T);w=meas-shift.mean(0)
        report['pair_'+str(floor)]=dict(measured=meas.tolist(),predicted=q(shift),d2=w@np.linalg.solve(V,w),error=np.sqrt(np.diag(V)).tolist())
    if 'nohip' in case:report['hip']=hip_test(d)
    if case=='main':table(OUTPUT/'rv_inventory.csv',rv_inventory(make()))
    table(OUTPUT/(case+'_ephemeris.csv'),ephemeris(d))
    (OUTPUT/(case+'_checks.json')).write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(case,report['direction'],flush=True)
    for label in ['published','new','held_out','gravity']:
        print(label,'d2 %.2f'%report[label]['d2'],[(x['epoch'],round(x['angle_model'][2],2),round(x['pa_z'],2),round(x['rho_z'],2)) for x in report[label]['rows']],flush=True)
    if 'hip' in report:print('hip',report['hip']['2.16_0.0'],flush=True)
if __name__=='__main__':
    for name in sys.argv[1:] or ['main']:full_summary(name)
