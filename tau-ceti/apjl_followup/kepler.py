"""Conventions for photocentre orbits, simulated reflex motion and dated RVs."""
from paths import *
from scipy.optimize import least_squares
def Esolve(M,e):
    # Reduce before iteration. Bisection fallback for extreme eccentricity.
    M=(np.asarray(M)+np.pi)%(2*np.pi)-np.pi
    e=np.asarray(e)
    E=M+.85*np.sign(np.sin(M))*e
    for _ in range(13):
        d=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
        E-=d
        if np.max(abs(d))<3e-13:break
    if np.max(abs(E-e*np.sin(E)-M))>5e-12:
        lo=M-e;hi=M+e
        for _ in range(53):
            E=(lo+hi)/2
            test=E-e*np.sin(E)<M
            lo=np.where(test,E,lo)
            hi=np.where(test,hi,E)
    assert np.max(abs(E-e*np.sin(E)-M))<3.e-10
    return E
def rvorbit(E,e):
    # Unit-amplitude coefficients of cos(omega), sin(omega). Positive receding.
    c=np.cos(E)
    return np.stack([(1-e*e)*c/(1-e*c),-np.sqrt(1-e*e)*np.sin(E)/(1-e*c)],axis=-1)
def velmat(t,P,e,off):
    return rvorbit(Esolve(2*np.pi*((t-EPOCH-off)/P),e),e)
def unit_rv(t,r):
    w=np.deg2rad(r.omega)
    return velmat(t,r.P,r.e,r.t0)@np.array([np.cos(w),np.sin(w)])
def sky(inc,Om,w):
    """Radians in, [B,A,G,F] out. Orientation of the luminous primary."""
    s=np.sin(Om);c=np.cos(Om);si=np.sin(w);co=np.cos(w);ci=np.cos(inc)
    return np.stack([s*co+c*si*ci,c*co-s*si*ci,-s*si+c*co*ci,-c*si-s*co*ci],axis=-1)
def pal(dt,X,P,e,t0):
    E=Esolve(2*np.pi*(dt-t0)/P,e)
    return np.column_stack([f*X[:,j] for f in (np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)) for j in (0,1)])
def design(s,r):
    return pal(s.a.year_offset.to_numpy()*Y,s.X,r.P,r.e,r.t0)
def constants(r):
    return r.alpha*1000*sky(*np.deg2rad([r.inc,r.node,r.omega]))
def ks(P,e,alpha,plx,inc):
    return KFAC*alpha/(plx*P)*np.sin(np.deg2rad(inc))/np.sqrt(1-e*e)
def catalogue_record(x,label,source,hd,hip):
    r=dict(label=label,source_id=x.source_id,HD=int(hd),HIP=int(hip),origin=source,P=x.period,dP=x.period_error,
        alpha=x.semi_major_axis,dalpha=x.semi_major_axis_error,e=x.eccentricity,de=x.eccentricity_error,
        inc=x.inclination,dinc=x.inclination_error,node=x.pos_ascending_node,dnode=x.pos_ascending_node_error,
        omega=x.arg_periastron,domega=x.arg_periastron_error,t0=x.t_periastron,dt0=x.t_periastron_error,
        plx=x.parallax,dplx=x.parallax_error,rv_used=x.rv_used)
    q=sky(*np.radians([r['inc'],r['node'],r['omega']]))*r['alpha']
    published=[x.b_thiele_innes,x.a_thiele_innes,x.g_thiele_innes,x.f_thiele_innes]
    r['sky_check_uas']=np.max(abs(q-published))*1e3
    r['K']=ks(r['P'],r['e'],r['alpha'],r['plx'],r['inc'])
    return r
def make_cases():
    y=inp('sources8').set_index('source_id')
    rows=[]
    for x in read(UP/'inputs/reported.tsv').itertuples():
        hip,hd,sid=PILOTS[x.star]
        plx=y.loc[sid,'parallax']
        rows.append(dict(label=x.star,source_id=sid,HD=hd,HIP=hip,origin='Kervella A.8',
          P=x.period,dP=x.period_err,alpha=x.axis_mas,dalpha=x.axis_err,e=0.,de=0.,
          inc=x.inc,dinc=x.inc_err,node=x.node,dnode=x.node_err,omega=x.latitude,domega=x.latitude_err,
          t0=0.,dt0=0.,plx=plx,dplx=np.nan,rv_used=np.nan,sky_check_uas=np.nan,
          K=ks(x.period,0,x.axis_mas,plx,x.inc)))
    q=out('bright_alternatives').set_index('source_id')
    g={v:'HIP '+str(k) for k,v in GIANTS.items()}
    g.update({PILOTS[k][2]:k+' OA' for k in ['Delta Pav','Beta Hyi','Tabit']})
    g.update({'5849837854861497856':'Alpha Cir OA','553480551264062848':'HD 33564 OA','1486476022094747008':'HD 128198','5663166996869197312':'HD 82747'})
    for table,models,org in [('oa_supp_full',g,'OA supp'),
           ('bright_orbits',{'5849837854861497856':'Alpha Cir','553480551264062848':'HD 33564'},'Orbital supp')]:
        data=inp(table)
        for sid,k in models.items():
            x,=data[data.source_id==sid].itertuples()
            rows.append(catalogue_record(x,k,org,q.loc[sid,'HD'],q.loc[sid,'HIP']))
    x,=inp('multi_bright').query("source_id=='1676282377934772608'").itertuples()
    rows.append(catalogue_record(x,'HD 113337','OA Jerk main',113337,63584))
    a=pd.DataFrame(rows)
    c=inp('exos').set_index('source_id')
    a['candidate_id']=[c.loc[z.source_id,'gaia_candidate_id'] if z.source_id in c.index and (
        (z.origin=='OA supp' and c.loc[z.source_id,'solution_type']=='OrbitalAlternative') or
        (z.origin=='Orbital supp' and c.loc[z.source_id,'solution_type']=='Orbital') or
        (z.origin=='OA Jerk main' and c.loc[z.source_id,'solution_type']=='OrbitalAlternativeJerk')) else '' for z in a.itertuples()]
    assert np.isfinite(a[['P','K','alpha','inc','e','omega','t0','node']]).all().all()
    assert a.sky_check_uas.max()<.3
    print(a[['label','P','alpha','inc','e','K','candidate_id']].round(3).to_string(index=False))
    save('orbits',a,17)
    return a
def galland():
    """Read plotted vertical bars, from top and O-C panels of Galland Fig. 1."""
    import fitz
    f=TMP/'galland.pdf'
    assert sha(f)=='47d337c51380e763933b65a1d4ed677fb6aa029e76430d704fddd8b6c96ca0c8'
    doc=fitz.open(str(f))
    a=doc[1].get_drawings()
    b=a[0]['items']+a[1]['items']
    x=[p[1].x for p in b if p[0]=='l' and abs(p[1].y-471.61)<.02 and abs(p[1].x-p[2].x)<.01 and 4<abs(p[2].y-p[1].y)<4.5]
    y=[p[1].y for p in b if p[0]=='l' and abs(p[1].x-333.85)<.02 and abs(p[1].y-p[2].y)<.01 and 4<abs(p[2].x-p[1].x)<4.5]
    assert len(x)==len(y)==5,(x,y)
    tx=np.polyfit(sorted(x),np.arange(53100,53501,100),1)
    vy=np.polyfit(sorted(y,reverse=True),np.arange(-200,201,100),1)
    p=[g for g in a if g['color']==(1.,0.,0.) and len(g['items'])==60]
    def measure(k):
        d=p[k]['items']
        xx,yy,err=[],[],[]
        for i in range(0,30,2):
            v,w=d[i],d[i+30]
            assert tuple(v[1])==tuple(w[1])
            xx.append(v[1].x);yy.append(v[1].y)
            err.append((v[2].y-w[2].y)/2)
        return np.array([xx,yy,err])
    xx,yy,err=measure(0)
    ox,oy,oe=measure(1)
    assert np.allclose(xx,ox)
    rv=np.polyval(vy,yy)
    sigma=-vy[0]*err
    t=np.polyval(tx,xx)+2400000.
    # Check independently against lower O-C panel, with same errors.
    s0=a[-1]['items'][0][1].y
    omc=(s0-oy)*60/(528.649-471.609)
    np.testing.assert_allclose(sigma,oe*60/(528.649-471.609),atol=.25)
    fit=least_squares(lambda v:(rv-v[5]-v[4]*(velmat(t,v[0],v[2],v[1]+2400000.-EPOCH)@
                  np.array([np.cos(np.deg2rad(v[3])),np.sin(np.deg2rad(v[3]))])))/sigma,
                  [388.,52603.,.34,205.,232.,107.])
    print('ELODIE check, P,T,e,w,K,gamma',fit.x.round(4),'RMS',np.std(fit.fun*sigma),np.std(omc))
    np.testing.assert_array_less(abs(fit.x-[388.,52603.,.34,205.,232.,107.]),[3,8,.02,4,5,6])
    assert np.max(abs(fit.fun*sigma-omc))<2.0
    save('elodie_fit',[dict(zip('P T e w K gamma'.split(),fit.x),rms=np.std(fit.fun*sigma),
                           plotted_rms=np.std(omc),maxdiff=np.max(abs(fit.fun*sigma-omc)))])
    save('elodie',dict(t=t,rv=rv,sigma=sigma,plotted_oc=omc))
if __name__=='__main__':
    make_cases()
    galland()
