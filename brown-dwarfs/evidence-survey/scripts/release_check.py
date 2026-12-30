"""Gaia DR2 to DR4 release checks against a single source's DR4 scan record.

The DR2 and DR3 projections approximate the observing windows, using DR4
calibration and DR4 scan acceptance. All catalogue solutions are checks.
No DR2, DR3 or DR4 catalogue score is multiplied into a DR4 epoch fit.
"""
from robust_summary import *
import numpy as np,hashlib
C=D/'provenance'/'catalogue'
G=D/'provenance'/'gaia'
YR=365.25;T0=51544.5+17.5*YR
MAS=180./np.pi*3600000.
fields='ra dec parallax pmra pmdec acceleration_ra acceleration_dec derivative_acceleration_ra derivative_acceleration_dec'.split()
def coords(a,b):
    a,b=np.radians([a,b])
    e=[-np.sin(a),np.cos(a),0.]
    n=[-np.sin(b)*np.cos(a),-np.sin(b)*np.sin(a),np.cos(b)]
    return np.array([e,n,np.cross(e,n)])
def catalogue(r,basis):
    p=coords(float(r['ra']),float(r['dec']))
    delta=basis@p[2]
    assert delta[2]>.9999
    mu=basis[:2]@p[:2].T@np.array([float(r[j]) for j in fields[3:5]])
    return np.r_[delta[:2]*MAS,float(r['parallax']),mu,[float(r[k]) for k in fields[5:] if r.get(k,'')!='']]
def covariance(r):
    C0=np.eye(5)
    for i,s in enumerate(fields[:5]):
        for j,v in enumerate(fields[:i]):
            C0[i,j]=C0[j,i]=float(r[v+'_'+s+'_corr'])
    V=np.array([float(r[k+'_error']) for k in fields[:5]])
    assert min(V)>0. and np.linalg.eigvalsh(C0)[0]>0.
    return V[:,None]*C0*V
def orbit(o,t,s,c):
    P,e,t0=[float(o[k])for k in ['period','eccentricity','t_periastron']]
    M=2.*np.pi*(t*YR-t0)/P
    E=M.copy()
    for _ in range(14):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    assert max(abs(E-e*np.sin(E)-M))<1.e-11
    A,B,F,H=[float(o[k+'_thiele_innes']) for k in 'abfg']
    inc,w,node=np.deg2rad([float(o[k]) for k in ['inclination','arg_periastron','pos_ascending_node']])
    a=float(o['semi_major_axis'])
    u,v=np.cos(E)-e,np.sqrt(1.-e*e)*np.sin(E)
    north=A*u+F*v;east=B*u+H*v
    x=a*(u*np.cos(w)-v*np.sin(w));y=a*(v*np.cos(w)+u*np.sin(w))*np.cos(inc)
    err=np.max(np.abs(np.r_[north-x*np.cos(node)+y*np.sin(node),east-x*np.sin(node)-y*np.cos(node)]))
    assert err<1.e-5,err
    return s*east+c*north,err
def from_qc(k,r):
    rec=read(G/(k+'_qc.csv'))
    assert all(v['source_id']==r['source_id'] for v in rec)
    q=lambda name:np.array(floats(rec,name))
    ra,dec=q('ra0'),q('dec0')
    assert max(np.ptp(ra),np.ptp(dec))<1.e-5
    assert abs(float(r['ra'])-ra[0])<2.e-6 and abs(float(r['dec'])-dec[0])<2.e-6
    t=(q('mjd_tcb')-T0)/YR;s,c=np.sin(q('psi')),np.cos(q('psi'))
    assert np.max(abs(t-q('t')))<1.e-6
    pf=q('pf')
    # Perspective correction consistent with the local tangent in the
    # survey. Gaia source parallaxes here set the negligible curvature
    # scale only. They never become restraints on the fitted parallax.
    pl=float(r['parallax']);V=float(r['rv_used_in_astrometry'] or 0.)*1.e3*86400.*YR/149597870700.
    d=V*pl/MAS
    mu=np.array([float(r[k]) for k in ['pmra','pmdec']])
    y=q('y')+d*t*(t*(s*mu[0]+c*mu[1])+pl*pf)
    return t,s,c,pf,q('tmpl'),q('sig'),y,coords(ra[0],dec[0]),mu*d
def design(t,s,c,pf,tmpl,epoch=2017.5,jerk=False,colour=True):
    tau=t+2017.5-epoch
    H=np.column_stack([s,c,pf,tau*s,tau*c])
    if jerk:
        # NSS convention, Eq. 11.5 of the DR4 processing documentation.
        assert epoch==2017.5
        g=.5*(tau**2-2.25)
        z=tau*(tau**2-4.)/6.
        H=np.c_[H,s*g,c*g,s*z,c*z]
    if colour:H=np.c_[H,tmpl]
    return H
def gls(H,C,r):
    L=np.linalg.cholesky(C)
    T=np.linalg.solve(L,H);u=np.linalg.solve(L,r)
    P,R0=np.linalg.qr(T)
    x=np.linalg.solve(R0,P.T@u)
    S=np.linalg.inv(R0)
    chi=np.linalg.norm(u-T@x)**2
    Cov=S@S.T
    np.testing.assert_allclose(Cov@(T.T@T),np.eye(T.shape[1]),atol=2.e-7)
    return x,Cov,chi
def run():
    cats={};manifest=[]
    for f in ['releases2','releases2fix','dr3_dr2_match','releases3','releases4','dr4all','dr4accel','dr4orb']:
        path=C/(f+'.csv')
        a=read(path)
        col='dr3_source_id' if f=='dr3_dr2_match' else 'source_id'
        cats[f]={r[col]:r for r in a}
        assert len(cats[f])==len(a)
        manifest.append(dict(data=path.relative_to(D),query=path.with_suffix('.adql').relative_to(D),nrow=len(a),
                   sha256=hashlib.sha256(path.read_bytes()).hexdigest(),request='https://gea.esac.esa.int/tap-server/tap/sync'))
    cats['releases2'].update(cats['releases2fix'])
    assert len(cats['releases2'])==len(cats['dr4all'])==21
    assert len(cats['dr4accel'])==14 and len(cats['dr4orb'])==2
    ids=[];est=[];orbs=[];audit=[]
    for target in read('provenance/reductions.csv'):
        k=target['hd'];sid=target['source_id']
        m=cats['dr3_dr2_match'][sid];sid2=m['dr2_source_id']
        r2=cats['releases2'][sid2];r3=cats['releases3'][sid]
        r4=cats['releases4'][sid];a=cats['dr4all'][sid]
        j=cats['dr4accel'].get(sid);o=cats['dr4orb'].get(sid)
        assert abs(float(m['angular_distance']))<5 and abs(float(m['magnitude_difference']))<.5,(k,m)
        assert (float(r2['ref_epoch']),float(r3['ref_epoch']),float(a['ref_epoch']))==(2015.5,2016.,2017.5)
        missing=not r4['parallax']
        assert missing==bool(not r4['pmra'])==bool(not r4['pmdec'])
        assert not missing or bool(j and j['solution_type']=='JerkColour')
        choice=j if missing else r4
        info=dict(key=k,source_id=sid,dr2_id=sid2,match_mas=m['angular_distance'],
           mag_diff=m['magnitude_difference'],missing=int(missing),source='nss_acceleration_astro' if missing else 'gaia_source',
           dr2=r2['parallax'],dr3=r3['parallax'],dr4=r4['parallax'],dr4_agis=a['parallax'],selected_pi=choice['parallax'],
           selected_pmra=choice['pmra'],selected_pmdec=choice['pmdec'],agis_ccds=a['astrometric_n_good_obs_al'],
           kept_ccds=target['ccds'],kept_scans=target['kept'],ruwe=r4['ruwe'])
        if j:
            info.update(jerk_pi=j['parallax'],jerk_ccds=j['astrometric_n_good_obs_al'],jerk_type=j['solution_type'])
        if o:info.update(orb_pi=o['parallax'],P=o['period'],dP=o['period_error'],orb_type=o['solution_type'])
        ids.append(info)
        t,s,c,pf,colour,sigma,y,F,dmu=from_qc(k,a)
        base=dict(key=k,source_id=sid)
        assert np.all(np.diff(t)>=0)
        group_id=np.cumsum(np.r_[True,np.diff(t)*YR>4.])
        S=np.diag(sigma**2+.035**2)+.03**2*(group_id[:,None]==group_id)
        stages=[('DR2',r2,2015.5,2016.3914678),('DR3',r3,2016.,2017.4041495),
                ('AGIS',a,2017.5,2022.)]
        if j:stages.append(('jerk',j,2017.5,2022.))
        if o:stages.append(('alternative',o,2017.5,2022.))
        for stage,r,epoch,end in stages:
            published=catalogue(r,F)
            if stage in ('DR2','DR3','AGIS'):
                cov=covariance(r)
                audit.append(dict(**base,stage=stage,condition=np.linalg.cond(cov),det=np.linalg.det(cov)))
            dt=epoch-2017.5
            use=t+2017.5<=end
            C0=S[np.ix_(use,use)]
            model=np.zeros(len(t))
            if stage=='alternative':
                model,error=orbit(o,t,s,c)
                orbs.append(dict(**base,period=o['period'],period_error=o['period_error'],ecc=o['eccentricity'],
                    amp=o['semi_major_axis'],significance=o['significance'],pi=o['parallax'],
                    checked=error,ccds=o['astrometric_n_good_obs_al'],t0=o['t_periastron']))
            y0=y-model
            for method in (['6','5'] if stage in ('DR2','DR3','AGIS') else ['10' if stage=='jerk' else '6']):
                H=design(t,s,c,pf,colour,epoch,stage=='jerk',method!='5')
                p=H.shape[1];A=H[use]
                v=dict(**base,stage=stage,method=method,year=epoch,n=len(A),rank=np.linalg.matrix_rank(A),cond=np.linalg.cond(A))
                if v['rank']!=p or len(A)<p+1:
                    est.append(v);continue
                q,U,chi=gls(A,C0,y0[use])
                v.update(chi=chi,dof=len(A)-p,perspective_mas=np.linalg.norm(dmu*dt**2))
                # Convert the fitted reference tangent into apparent coordinates
                # at the earlier publication epoch (mas and mas per year).
                q[:2]-=dmu*dt**2;q[3:5]-=2.*dmu*dt
                for i,name in enumerate(fields[:len(published)]):
                    v[name]=q[i];v['sigma_'+name]=np.sqrt(U[i,i])
                    v['cat_'+name]=published[i];v['difference_'+name]=q[i]-published[i]
                v.update(dpos=np.linalg.norm(q[:2]-published[:2]),dmu=np.linalg.norm(q[3:5]-published[3:5]))
                if method!='5':
                    v.update(fitted_colour=q[-1])
                    if r.get('pseudocolour') and r.get('nu_eff_used_in_astrometry'):
                        v.update(delivered_colour=float(r['pseudocolour'])-float(r['nu_eff_used_in_astrometry']))
                if stage=='jerk':
                    # Redo in an ordinary polynomial basis and transform back.
                    G0=H.copy()
                    G0[:,5:7]+=(2.25/2.)*G0[:,:2]
                    G0[:,7:9]+=(4./6.)*G0[:,3:5]
                    y1,_,z=gls(G0[use],C0,y0[use])
                    y1[:2]+=2.25*.5*y1[5:7];y1[3:5]+=(4./6.)*y1[7:9]
                    v.update(jerk_check=max(abs(chi-z),abs(q-y1).max()))
                    assert v['jerk_check']<1.e-5
                est.append(v)
    assert sum(d['missing'] for d in ids)==12
    summary('release_manifest',manifest);summary('release_ids',ids);summary('release_orbits',orbs)
    summary('release_checks',audit);summary('release_fits',est)
if __name__=='__main__':run()
