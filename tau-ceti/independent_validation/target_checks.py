"""τ Ceti scan-angle, annual, Hipparcos and velocity checks. No refitting on controls."""
from study import *
import csv
from positive import held
from rv_limits import veclimit,AU
import motion

DAYS=385.2
def shape():
    row=table('reported',I).iloc[0]
    assert row.star=='Tau Ceti' and row.period==DAYS
    inc,node,u=np.deg2rad([row.inc,row.node,row.latitude])
    sn,cn=np.sin(node),np.cos(node)
    cp,sp=np.cos(u),np.sin(u)
    ci=np.cos(inc)
    v=np.array([sn*cp+cn*ci*sp,cn*cp-sn*ci*sp,-sn*sp+cn*ci*cp,-cn*sp-sn*ci*cp])
    close(np.linalg.svd(v.reshape(2,2),compute_uv=False),[1.,abs(ci)])
    return v

def harmonics(s):
    a=np.arctan2(s.X[:,0],s.X[:,1])
    return np.column_stack([f(k*a) for k in [3,5] for f in [np.cos,np.sin]])

def angle_check(s):
    X=s.X
    K=harmonics(s)
    obs=s.a.copy()
    A=wave(s.a,DAYS)[0]
    z=A@shape()
    old=table('target',ROOT/'training/inputs')
    geo=[]
    rows=[]
    curves=[]
    visits=[]
    idx=np.random.default_rng(23122531).integers(s.st.groups,size=(BOOT,s.st.groups))
    def boot(e):
        ind=np.eye(s.st.groups)[s.g-1]
        return np.sqrt(np.take_along_axis(e**2@ind,idx,axis=1).sum(1)/ind.sum(0)[idx].sum(1))
    for variant,D in [('base',X),('K35',np.c_[X,K]),('AL_constant',np.c_[X,np.ones(len(X))]),
                      ('K35_constant',np.c_[X,K,np.ones(len(X))])]:
        q=project(D)
        M=np.eye(len(X))-q@q.T
        E=folds_error(D,s.fold,s.g,s.Z)
        EE=folds_error(np.c_[D,A],s.fold,s.g,s.Z)
        Ez=folds_error(np.c_[D,z],s.fold,s.g,s.Z)
        F=wave(s.a,GRID)
        U=project(M@F).transpose(0,2,1)
        fp=residual(D[:,[i for i in range(D.shape[1]) if i!=4]],X[:,4])
        template=M@z
        for days in [160.,Y,385.2,642.]:
            R=wave(s.a,days)[0]
            B=residual(D[:,[i for i in range(D.shape[1]) if i!=4]],R)
            W=project(B)
            eta=(W.T@fp)@(W.T@fp)/(fp@fp)
            zr=R@shape()
            f0=residual(D[:,[i for i in range(D.shape[1]) if i!=4]],zr)
            f1=M@zr
            geo.append(dict(fit=variant,days=days,parallax_fraction=eta,
                           canonical_corr=np.sqrt(eta),variance_inflation=1/(1-eta),
                           shape_before_plx=rms(590*f0),shape_after_plx=rms(590*f1),
                           shape_lost_fraction=1-(f1@f1)/(f0@f0)))
        for mi,m in enumerate(METHODS):
            for name in ['raw','old','visits','visits_G']:
                B=coefs(mi,name)
                y=s.y[:,mi]-s.corr(B[0])
                r=M@y
                T=np.c_[D,A]
                b=np.linalg.lstsq(T,y,rcond=None)[0]
                r9=y-T@b
                x5=np.linalg.lstsq(D,y,rcond=None)[0]
                scale=template@r/(template@template)
                err=errors(E,s,B,mi)
                err9=errors(EE,s,B,mi)
                errz=errors(Ez,s,B,mi)
                fixed=held(s,mi,y-590*z,D)
                e=boot(err[1:])
                gain=interval(e-boot(err9[1:]))
                gscale=interval(e-boot(errz[1:]))
                close(err[0],held(s,mi,y,D))
                close(err9[0],held(s,mi,y,T))
                power=np.sum((U@y)**2,axis=1)/(r@r)
                best=GRID[np.argmax(power)]
                if variant in ('base','K35') and mi==0:
                    curves.append(pd.DataFrame(dict(model=name,fit=variant,days=GRID,power=power)))
                if variant=='base' and name in ['raw','old','visits']:
                    rr=old[(old.method==m)&(old.name==name)&(old.period==DAYS)].iloc[0]
                    close([rms(err[0]),rms(err9[0])],[rr.cv5,rr.cv9],1.e-6)
                tag=dict(method=m,model=name,fit=variant)
                rows.append(dict(**tag,n=len(y),p=D.shape[1],cv5=rms(err[0]),cv9=rms(err9[0]),
                    gain=rms(err[0])-rms(err9[0]),lo=gain[0],hi=gain[1],cv_shape=rms(errz[0]),
                    shape_gain=rms(err[0])-rms(errz[0]),shape_lo=gscale[0],shape_hi=gscale[1],cv_590=rms(fixed),
                    rms5=rms(r),rms9=rms(r9),signed_radius=scale,
                    alpha=np.linalg.norm(b[-4:].reshape(2,2),ord=2),plx_change=b[4]-x5[4],
                    peak_days=best,peak_power=np.max(power),power_385=1-r9@r9/(r@r),
                    visible_rms=rms(r-r9),projected_590=rms(590*template)))
                if name=='visits' and variant in ['base','K35']:
                    for j in range(len(y)):
                        visits.append(dict(**tag,transit_id=obs.transit_id[j],year=2017.5+s.a.year_offset[j],
                            fov=s.a.fov[j],row=s.a.row[j],group=s.g[j],signed=y[j],residual_5=r[j],orbit_385=r[j]-r9[j],
                            predicted_590=590*template[j],scale_385=scale*template[j],residual_9=r9[j],
                            held_5=err[0,j],held_9=err9[0,j]))
    store_table('tau_geometry',geo)
    store_table('tau_checks',rows)
    store_table('tau_curves',pd.concat(curves,ignore_index=True))
    store_table('tau_visits',visits)
    print(pd.DataFrame(rows).query("method=='median' and model=='visits'")[['fit','cv5','cv9','lo','hi','signed_radius','peak_days']].round(2).to_string(index=False),flush=True)

def one_csv(name):
    with (I/name).open() as f:
        item,=csv.DictReader(f)
    return item

def hip_checks():
    path=I/'HD10700_hip2.abs'
    assert digest(path)==table('scans',ROOT/'training/inputs').digest_hip[0]
    raw=pd.read_csv(path,sep=r'\s+')
    def design(a):
        return np.array([a.CPSI,a.SPSI,a.PARF,a.EPOCH*a.CPSI,a.EPOCH*a.SPSI]).T
    good=[]
    for j in range(-1,len(raw)):
        a=raw if j<0 else raw.drop(index=j)
        b=np.linalg.lstsq(design(a)/a.SRES.values[:,None],a.RES.values/a.SRES.values,rcond=None)[0]
        if np.max(abs(b))<.005:good.append(j)
    assert int(one_csv('hip2_esa.csv')['f1'])==1 and good==[26]
    f=raw.drop(index=26).reset_index(drop=True)
    t=f.EPOCH.values+1991.25
    a=pd.DataFrame(dict(year_offset=t-2017.5,east=f.CPSI,north=f.SPSI))
    R=wave(a,DAYS)[0]
    z=R@shape()
    y=f.RES.values*1000
    sigma=f.SRES.values*1000
    X=design(f)
    W=1/sigma
    def rem(A,val):return residual(A*W[:,None],val*W)/W
    r=rem(X,y)
    u=rem(X,z)
    fitted=(u*W)@(r*W)/((u*W)@(u*W))
    se=1./np.linalg.norm(u*W)
    e=rem(np.c_[X,R],y)
    f['year']=t
    f['observed_uas']=r
    f['template_590_uas']=590*u
    f['free_uas']=r-e
    f['scaled_uas']=fitted*u
    f['sigma_uas']=sigma
    store_table('hip_visits',f)
    result=dict(n=len(raw),omitted_row=27,n_used=len(f),n_groups=f.IORB.nunique(),
       fitted_uas=fitted,formal_error_uas=se,rms_uas=rms(r),rms_projected_uas=rms(590*u),
       delta_chi2_4dof=np.sum(((r*W)**2-(e*W)**2)),delta_chi2_590=np.sum(((r*W)**2-((r-590*u)*W)**2)))
    dump('hip_check',result)
    print('Hipparcos',result,flush=True)

def rv_checks(s):
    a=table('tau_lick',I)
    t=a.t.to_numpy()
    cy=(t-EPOCH)/DAYS
    w=1./np.hypot(a.sigma.to_numpy(),5.)
    X=np.c_[pd.get_dummies(a.era,dtype=float),(t-t.mean())/3652.5]
    v=a.rv.to_numpy()
    item=veclimit(X,t,v,w,DAYS,np.random.default_rng(10700242),90.)
    base=table('tau_lick_limits',ROOT/'training/inputs').iloc[0]
    close([item['K'],item['K95']],[base.K,base.K95],1.e-6)
    R=np.column_stack([np.cos(2*np.pi*cy),np.sin(2*np.pi*cy)])
    H=np.c_[X,R]
    b=np.linalg.lstsq(H*w[:,None],v*w,rcond=None)[0]
    a['phase']=cy%1
    a['resid']=v-X@b[:-2]
    a['fit']=R@b[-2:]
    a['w_sigma']=1/w
    k=590./(s.st.parallax*1e3)*2*np.pi*AU/(DAYS*86400.)*np.sin(np.deg2rad(48.))
    a['orbit_plus']=k*np.cos(2*np.pi*cy+np.deg2rad(311.))
    store_table('rv_visits',a)
    inp=dict(**item,K_reference=k,n=len(a),original=a.n.sum(),
           asini95=item['K95']*DAYS*86400./(2*np.pi*AU)*1000*s.st.parallax,
           cos=b[-2],sin=b[-1],max_i_deg=np.degrees(np.arcsin(item['K95']/k*np.sin(np.deg2rad(48.)))))
    dump('rv_check',inp)
    print('Lick K95 and reference',item['K95'],k)

if __name__=='__main__':
    lock()
    s=tau_star()
    hip_checks()
    rv_checks(s)
    angle_check(s)
