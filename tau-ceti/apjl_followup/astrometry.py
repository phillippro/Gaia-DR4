"""Apply frozen or leave-star-out calibration; refit each withheld time block."""
import sys, json
from paths import *
from kepler import constants,design,sky,ks,catalogue_record
from functools import lru_cache
from urllib.parse import urlparse,parse_qs
sys.path.insert(0,str(UP))
import study as st
from positive import held
from bright_archive import table_map
from data import array,vector
assert EPOCH==st.EPOCH
PRIOR={t[-1] for t in PILOTS.values()}|set(GIANTS.values())
MODELS=['raw','old','visits']
@lru_cache(None)
def pool():return st.original()
@lru_cache(None)
def indices():return {s.sid:j for j,s in enumerate(pool().stars)}
@lru_cache(None)
def coef(m,k,omit):
    p=pool()
    t=p.train[p.train!=omit]
    v=st.fit(p,m,k,t,excluded=[omit])
    if len(t)==58:st.close(v,st.coefs(m,k)[0])
    return v,len(t)
def coefficients(sid,m,k):return coef(m,k,indices().get(sid,-1) if indices().get(sid,-1) in pool().train else -1)
def source_ids(url):
    return parse_qs(urlparse(url).query)['ID'][0].split(',')
def unpack(folder='epoch',packs=('requests','more_requests'),partial=False):
    """Normalize archives. No blind archive extraction. Check every requested ID."""
    cache=TMP/folder;cache.mkdir(exist_ok=True)
    rows=[]
    for p in packs:
        for f,u in json.loads((OUT/(p+'.json')).read_text()).items():
            path=RAW/f
            exp=source_ids(u)
            if partial and not path.exists():continue
            try:
                tables=table_map(path.read_bytes(),exp)
            except (KeyError,ValueError,TypeError,AttributeError,OSError) as exc:
                if partial:
                    print('Incomplete',f,str(exc)[:95])
                    continue
                raise
            for sid,part in tables.items():
                assert sid in exp and sid.isdigit()
                dest=cache/(sid+'.csv')
                dest.write_bytes(part)
                rows.append(dict(source_id=sid,batch=f,n=len(part.splitlines())-1,md=sha(dest)))
    a=pd.DataFrame(rows)
    assert a.source_id.is_unique
    if not partial:
        save(folder+'_provenance',a)
    return a
@lru_cache(None)
def bright():return inp('bright6').set_index('source_id')
@lru_cache(None)
def systemic():
    a=inp('nearest')
    assert (a.groupby('source_id').rv_spect.nunique()==1).all()
    return dict(zip(a.source_id,a.rv_spect))
def epoch_location(sid):
    path=TMP/'epoch'/(sid+'.csv')
    if path.exists():return path
    if sid in PRIOR:
        root=BASE/'validation/work'
        if sid==st.TAU:return UP/'mirror/esa_tau.csv'
        return (root/'bright' if sid in GIANTS.values() else root)/(sid+'.csv')
    return path
def get_meta(sid,mode):
    t=bright().loc[sid]
    plx=t.parallax if np.isfinite(t.parallax) else 0.
    if sid in PRIOR:
        # Reproduce frozen CCD reduction, including the original tau perspective.
        if sid==st.TAU:plx,v=273.8097,-16.597
        else:v=0.
        if mode=='perspective':
            if sid in systemic():plx,v=t.parallax,systemic()[sid]
            else:
                # Hekker Table 1 values, km/s
                v={GIANTS[112724]:-12.59,GIANTS[68895]:27.2,GIANTS[83000]:-55.86}[sid]
    else:
        v=vmap().get(sid,np.nan)
        if not np.isfinite(v):v=0.
    return t,plx,v
@lru_cache(None)
def vmap():
    rv=inp('rvflags')
    return dict(zip(rv.source_id,rv.radial_velocity))
def epoch(sid,mode='frozen'):
    t,plx,v=get_meta(sid,mode)
    return st.Epochs(epoch_location(sid),sid,plx=plx,rv=v)
def load_star(sid,hip=0,mode='frozen',refresh=False):
    if not refresh and sid in indices() and mode=='frozen':return pool().stars[indices()[sid]]
    t,plx,v=get_meta(sid,mode)
    c=st.epoch_star(sid,mode,t.phot_g_mean_mag,t.bp_rp,plx,v,int(hip),epoch_location(sid))
    if sid in PRIOR and mode=='frozen':
        q=pool().stars[indices()[sid]]
        st.close(c.X,q.X)
        st.close(c.fold,q.fold,1.e-4)
        st.close(c.y,q.y,1.e-4)
    return c
def detector(s):
    if 'n_gate4' in s.a:
        g=s.a.n_gate4.sum()
        a=s.a.n_sat.sum()
    else:
        g=s.st.gate4
        a=s.st.sat
    return g/s.a.ccd.sum(),a/s.a.ccd.sum()
def nuisance(s,r,option='five'):
    X=s.X
    if option in ['quadratic','cubic']:
        t=s.a.year_offset.to_numpy()
        for power in range(2,4 if option=='cubic' else 3):X=np.c_[X,s.X[:,:2]*t[:,None]**power]
    if option=='offset':X=np.c_[X,np.ones(len(X))]
    return X
def geom(a):
    m=a.reshape(2,2)
    v=np.linalg.svd(m,compute_uv=False)
    # [B,A],[G,F] is stored by coordinates. det = -alpha^2 cos i.
    return v[0],np.degrees(np.arccos(np.clip(-np.linalg.det(m)/v[0]**2,-1.,1.)))
def eligible(s):
    g,b=detector(s)
    return Gzone(s.st.G) and g>=.95 and np.isfinite(s.st.color)
def orbit_score(s,r,m,k,mode='frozen',option='five',save_arrays=False):
    X=nuisance(s,r,option)
    A=design(s,r)
    pred=A@constants(r)
    coeff,n=coefficients(s.sid,m,k)
    c=s.corr(coeff)
    y=s.y[:,m]-c
    base=held(s,m,y,X)
    fixed=held(s,m,y-pred,X)
    signed=held(s,m,y,np.column_stack([X,pred]))
    free=held(s,m,y,np.column_stack([X,A]))
    Z=st.residual(X,np.column_stack([y,c,pred,A]))
    res,cb,v=Z[:,:3].T
    U=Z[:,3:]
    f=np.linalg.lstsq(U,res,rcond=None)[0]
    a,inc=geom(f)
    scale=(v@res)/(v@v)
    proj=(v@cb)/(v@v)
    # Projection on parallax after removing all the other nuisance columns.
    tmp=st.residual(np.delete(X,4,axis=1),np.c_[pred,X[:,4]])
    q,pl=tmp.T
    coeff_pl=(pl@q)/(pl@pl)
    loss=(pl@q)**2/((q@q)*(pl@pl))
    gate,sat=detector(s)
    row=dict(label=r.label,source_id=s.sid,origin=r.origin,mode=mode,nuisance=option,method=st.METHODS[m],model=k,
        p=r.P,alpha=r.alpha,G=s.st.G,color=s.st.color,n=len(s.a),groups=len(np.unique(s.g)),nccd=int(s.a.ccd.sum()),
        cal_n=n if k!='raw' else 0,gate4=gate,sat=sat,in_range=eligible(s),inside_colour=Czone(s.st.color),
        base=st.rms(base),fixed=st.rms(fixed),signed=st.rms(signed),free=st.rms(free),
        gain_fixed=st.rms(base)-st.rms(fixed),gain_signed=st.rms(base)-st.rms(signed),gain_free=st.rms(base)-st.rms(free),
        axis_free_uas=a,i_free=inc,scale=scale,projected_correction=proj,projected_template=st.rms(v),
        parallax_loss=loss,plx_response_uas=coeff_pl,cond=np.linalg.cond(np.c_[X,A]),
        delta_plx_uas=np.linalg.lstsq(X,y-U@f,rcond=None)[0][4]-np.linalg.lstsq(X,y-A@f,rcond=None)[0][4],
        c00=f[0],c01=f[1],c10=f[2],c11=f[3],data_rms=st.rms(res),free_rms=st.rms(res-U@f))
    if not save_arrays:return row,None
    vals=pd.DataFrame(dict(label=r.label,source_id=s.sid,method=st.METHODS[m],model=k,nuisance=option,
        transit_id=s.a.transit_id,year=s.a.year_offset+2017.5,group=s.g,res=res,correction=cb,template=v,
        scaled=scale*v,free=U@f,east=s.X[:,0],north=s.X[:,1],parallax=s.X[:,4],
        cv0=base,cv_fixed=fixed,cv_signed=signed,cv_free=free))
    return row,vals
def named(partial=False):
    rows=[];values=[]
    cases=out('orbits')
    for sid,q in cases.groupby('source_id',sort=False):
        if partial and sid not in PRIOR and not epoch_location(sid).exists():continue
        for mode in ['frozen','perspective'] if sid in PRIOR else ['frozen']:
            s=load_star(sid,int(q.HIP.iloc[0]),mode,refresh=True)
            for r in q.itertuples():
                # Include an explicitly labelled extrapolation for beta Hyi.
                models=MODELS if eligible(s) or sid in PRIOR else ['raw']
                options=['five','offset'] if mode=='frozen' else ['five']
                if r.label=='HD 113337':options.extend(['quadratic','cubic'])
                for option in options:
                    for m in range(2):
                        for k in models:
                            show=(mode=='frozen' and option in ['five','cubic'])
                            z,v=orbit_score(s,r,m,k,mode,option,show)
                            rows.append(z)
                            if show:values.append(v)
    a=save('named_astrometry',rows)
    save('gaia_residuals',pd.concat(values,ignore_index=True),16)
    p=a[(a['mode']=='frozen')&(a.nuisance=='five')&(a.method=='median')]
    print(p[['label','model','scale','base','gain_fixed','gain_signed','gain_free','parallax_loss']].round(3).to_string(index=False))
    # Previously reported controls are an external numerical regression test.
    b=read(GEO/'nss_orbits.tsv')
    y=a[(a['mode']=='frozen')&(a.nuisance=='five')].merge(b,on=['source_id','method','model'],suffixes=['','_old'])
    assert len(y)==12
    for c,d in [('gain_fixed','fixed_gain'),('gain_free','free_gain'),('scale','scale_old')]:
        np.testing.assert_allclose(y[c],y[d],atol=1.e-4)
    if not partial:assert set(a.label)==set(cases.label)
if __name__=='__main__':named()
