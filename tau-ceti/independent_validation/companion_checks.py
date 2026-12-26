"""Independent periods and DR4-derived orbit diagnostics remain distinct."""
from study import *
from positive import held
from colour import estimate_field

def sky_coeff(r):
    # Order is east*cosE, north*cosE, east*sinE, north*sinE.
    i,o,w=np.deg2rad([r.inclination,r.pos_ascending_node,r.arg_periastron])
    c,s=np.cos(o),np.sin(o)
    p,q=np.cos(w),np.sin(w)
    e=np.cos(i)
    beta=np.array([s*p+c*q*e,c*p-s*q*e,-s*q+c*p*e,-c*q-s*p*e])
    a=1.e3*r.semi_major_axis
    if np.isfinite(r.a_thiele_innes):
        published=np.array([r.b_thiele_innes,r.a_thiele_innes,r.g_thiele_innes,r.f_thiele_innes])*1000
        close(beta*a,published,.15)
    return beta
def orbit_record(s,method,m,name,X,A,pred,label,period,kind,coefficients=None):
    k=coefs(m,name)[0] if coefficients is None else coefficients
    y=s.y[:,m]-s.corr(k)
    E0=held(s,m,y,X)
    E1=held(s,m,y,np.c_[X,A])
    r=residual(X,y)
    T=residual(X,A)
    b=np.linalg.lstsq(T,r,rcond=None)[0]
    w=T@b
    row=dict(source_id=s.sid,hip_id=s.hip,method=method,model=name,label=label,kind=kind,days=period,
                 n=s.st.n,base=rms(E0),cv4=rms(E1),gain4=rms(E0)-rms(E1),imprint=rms(w),
                 condition=np.linalg.cond(np.c_[X,A]),radius=np.linalg.norm(b.reshape(2,2),ord=2))
    if pred is not None:
        vec=pred
        t=residual(X,vec)
        scale=t@r/(t@t)
        cv=rms(held(s,m,y,np.c_[X,vec]))
        row.update(predicted_rms=rms(t),scale=scale,cv_shape=cv,gain_shape=rms(E0)-cv,
                  cv_fixed=rms(held(s,m,y-vec,X)))
    return row

def raw(name):
    return pd.read_csv(ROOT/'raw'/(name+'.csv'),dtype={'source_id':str,'solution_id':str,'flags':str})
def nss_list():
    dfs=[]
    for prod in ['nss_two_body_orbit','nss_acceleration_astro','nss_multiple_orbits','nss_multiplicity',
                 'nss_two_body_orbit_supp','nss_acceleration_astro_supp','nss_multiple_orbits_supp']:
        f=raw(prod)
        if not len(f):continue
        cols=['source_id','solution_id','solution_type','period','period_error','semi_major_axis','semi_major_axis_error',
              'eccentricity','significance','flags','semi_amplitude_primary','number_of_pairs']
        a=f[[k for k in cols if k in f]].copy()
        a['table']=prod
        dfs.append(a)
    nss=pd.concat(dfs,ignore_index=True)
    rows=table('roster')
    v=rows[['source_id','hip_id','HD','tier','status']].copy()
    v['group']='adjacent'
    old=table('identities',ROOT/'training/inputs')[['source_id','hip_id','HD','split']].copy().rename(columns={'split':'group'})
    pilot=table('pilot',ROOT/'annual/inputs')[['source_id','label']].copy().rename(columns={'label':'group'})
    other=pd.DataFrame([dict(group='beta_pic',source_id=BETA,hip_id=27321,HD=39060)])
    z=pd.concat([v,old,pilot,other],ignore_index=True)
    assert z.source_id.nunique()==142
    nss=nss.merge(z,on='source_id',how='left',validate='many_to_one')
    assert nss.group.notna().all()
    store_table('dr4_flags',nss)
    sp=raw('spurious')
    assert sp.source_id.is_unique and set(sp.source_id)<=set(z.source_id)
    assert sp.astro_n_obs.isna().all()
    dump('nss_counts',dict(queried=len(z),matches=nss.source_id.nunique(),rows=len(nss),
             main_sample=nss[nss.status=='included'].source_id.nunique(),spurious_queried=len(z)-1,
             spurious_rows=len(sp),astro_counts=int(sp.astro_n_obs.notna().sum())))
    ch=raw('changed')
    info=[]
    for r in rows[rows.status=='no_id'].itertuples():
        d=3600.*np.hypot((ch.ra-r.dr3_ra)*np.cos(np.deg2rad(r.dr3_dec)),ch.dec-r.dr3_dec)
        i=d.idxmin()
        q=dict(hip_id=r.hip_id,initial=r.source_id,accepted=False)
        if d[i]<5.:
            q.update(neighbour=ch.source_id[i],distance_dr3_arcsec=d[i],magnitude=ch.phot_g_mean_mag[i])
        info.append(q)
    store_table('id_check',info)
    return nss

def run():
    nss=nss_list()
    stars={s.sid:s for s in cohort()}
    pic=beta_star()
    stars[BETA]=pic
    refs={44127:('SB9',4028.0),40526:('NASA_2024',605.2),86263:('SB9',2.2923)}
    assert set(refs)==set(table('stars').query("tier=='orbit'").hip_id)
    rows=[]
    for s in stars.values():
        if s.hip not in refs:continue
        label,period=refs[s.hip]
        for m,method in enumerate(METHODS):
            for name in ['raw','old','visits']:
                item=orbit_record(s,method,m,name,s.X,wave(s.a,period)[0],None,label,period,'external_period')
                rows.append(item)
    supp=raw('nss_two_body_orbit_supp')
    for r in supp.itertuples():
        if r.source_id not in stars:continue
        s=stars[r.source_id]
        A=kepler(s.a,r.period,r.eccentricity,EPOCH+r.t_periastron)
        fixed=A@sky_coeff(r)*1.e3*r.semi_major_axis
        for m,method in enumerate(METHODS):
            for name in ['raw','old','visits']:
                item=orbit_record(s,method,m,name,s.X,A,fixed,r.solution_type,r.period,'DR4_same_mission')
                item.update(archive_radius=1000*r.semi_major_axis,archive_se=1000*r.semi_major_axis_error,
                    fitted_signed=1000*r.semi_major_axis*item['scale'],e=r.eccentricity)
                rows.append(item)
    f=pd.DataFrame(rows)
    store_table('companion_tests',f)
    cols=['hip_id','days','kind','base','cv4','gain4','radius','fitted_signed','gain_shape']
    print(f.query("method=='median' and model=='visits'")[cols].round(3).to_string(index=False))
    # Indicator only. Keep all stars for the primary result.
    z=table('stars')
    z['has_DR4_flag']=z.source_id.isin(nss.source_id)
    out=[]
    for a in ['all','blue','red']:
        for b in ['all','screened','orbit','caution']:
            d=z.copy()
            if a!='all':d=d[d.side==a]
            if b!='all':d=d[d.tier==b]
            core=d[~d.has_DR4_flag]
            out.append(dict(side=a,tier=b,n=len(d),flagged=d.has_DR4_flag.sum(),no_flag=len(core),
                     median_gain=core.gain.median(),positive=(core.gain>0).sum()))
    store_table('same_mission_filter',out)
if __name__=='__main__':run()
