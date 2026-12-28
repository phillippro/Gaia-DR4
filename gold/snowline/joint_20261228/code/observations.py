"""Compact observing windows. The primary RV survey defines the schedule for each comparison star."""
from shared import *
from scipy.linalg import solve_triangular

def nightly(jd,y,s,inst,activity):
    """One inverse-variance mean per instrument per integer JD. Activity is ancillary."""
    night=(jd.astype(np.int64)-2400000)*16+inst
    label,key=np.unique(night,return_inverse=True)
    def avg(v,extra=1.):
        w=extra/s**2
        u=np.bincount(key,w)
        return np.bincount(key,np.nan_to_num(v)*w)/np.where(u>0,u,np.nan)
    return avg(jd),avg(y),np.bincount(key,1/s**2)**-.5,(label%16).astype(int),avg(activity,np.isfinite(activity))

def rvdesign(t,ch,ac):
    v=np.unique(ch)
    offsets=(ch[:,None]==v).astype(float)
    a=np.zeros(len(t))
    for tag in v:
        use=(ch==tag)&np.isfinite(ac)
        if use.sum()<10:continue
        act=ac[use];s=mad(act)
        if s>1e-8:a[use]=np.clip((act-np.median(act))/s,-4,4)
    return offsets,a

def noise(t,y,s,ch):
    """Robust local scatter, pooled if scarce. Includes unresolved RV variations on the measured lags."""
    v=(ch[1:]==ch[:-1])
    if not v.any():return 4.
    dt=np.diff(t)[v]
    ix=np.argsort(dt)[:min(len(dt),max(10,np.sum(dt<12)))]
    dy=np.diff(y)[v][ix]
    local=np.median(np.abs(dy))*1.4826/np.sqrt(2)
    floor=np.median(((s[:-1]**2+s[1:]**2)*.5)[v][ix])
    return max(1.5,np.sqrt(max(local**2-floor,0.)))

def rvbins(data,sub):
    jd,y,s,ch,a=nightly(*[data[k][sub] for k in ('day','velocity','sigma','instrument','activity')])
    for c in np.unique(ch):
        j=ch==c
        y[j]-=np.median(y[j])
    jitter=noise(jd,y,s,ch)
    return jd-REF,y,s,ch,a,jitter

def linear_al(t,c,s,pf,template,use):
    design=np.column_stack([s,t*s,c,t*c,pf])
    if use and np.isfinite(template).all() and np.linalg.norm(template)>0:
        design=np.column_stack((design,template))
    return design

def prefit(x,y,error):
    """Taper outliers on the observed scatter scale, without forcing a single-star fit."""
    X=x/error[:,None]; Y=y/error
    w=np.ones(len(X))
    for _ in range(4):
        sol=np.linalg.lstsq(X*w[:,None],Y*w,rcond=1e-11)[0]
        d=Y-X@sol
        sig=max(1.,mad(d))
        w=np.minimum(1,5.*sig/np.maximum(abs(d),1.e-9))
    return sol,sig,d

def earlier(z,g,ih):
    """Calibrated earlier position divided by L. No EDR3 or HIP short-term motion enters a fit."""
    h=np.array([number(z['epoch_'+j+'_hip']) for j in ('ra','dec')])
    t=np.array([number(z['epoch_'+j+'_gaia']) for j in ('ra','dec')])
    T=t-h
    L=2017.5-h
    r=np.cos(np.deg2rad(number(g['dec0'])))
    da=(number(z['gaia_ra'])-number(g['ra0'])+180.)%360.-180.
    x=np.array([r*da,number(z['gaia_dec'])-number(g['dec0'])])*3600000.
    rate=np.array([number(z['pmra_hg']),number(z['pmdec_hg'])])
    sig=T/L*np.array([number(z['pmra_hg_error']),number(z['pmdec_hg_error'])])
    rho=number(z['pmra_pmdec_hg'])
    cov=np.outer(sig,sig)*np.array([[1.,rho],[rho,1.]])
    dt,c,s,pf,err=[ih[k] for k in ('epoch','cpsi','spsi','pf','sres')]
    P=np.column_stack([c,s,c*dt,s*dt,pf])
    Q=np.array([[1,0,h[0]-1991.25,0,0],[0,1,0,h[1]-1991.25,0]])
    B=Q@np.linalg.pinv(P/err[:,None])/err
    np.testing.assert_allclose(B@P,Q,atol=2e-10)
    return (x-T*rate)/L,L,cov,B/L[:,None],(1991.25+dt-2017.5)*YEAR,c,s

def calibrate(g,z,tab):
    t,psi,pf,y,err,temp=[tab[k] for k in ('t','psi','pf','y','error','template')]
    c,s=np.cos(psi),np.sin(psi)
    err=np.hypot(err*float(g['k']),.025)
    y=y-pf*number(g['tentative_parallax_bias'],0.)
    use=bool(int(g['use_template'])) and len(t)>=20
    design=linear_al(t,c,s,pf,temp,use)
    sol,sig,d=prefit(design,y,err)
    # Use AGIS radial velocity or a precise RVS value. EDR3 velocities are a backstop when available.
    v=number(g['rv_used_in_astrometry'],0.)
    method='AGIS'
    if not v:
        v=number(g['radial_velocity'],0.) if number(g['radial_velocity_error'])<5 else 0.
        method='RVS'
    if not v:
        v=number(z.get('radial_velocity'),0.)
        method='HGCA' if v else 'none'
    pl=number(g['parallax'],number(z.get('parallax_gaia'),sol[4]))
    pe=number(g['pmra'],sol[1]);pn=number(g['pmdec'],sol[3])
    perspective=-t*(pl*v*1000.*YEAR*86400./AU/206264806.247)*(t*(pe*s+pn*c)+pl*pf)
    y-=perspective
    sol,sig,d=prefit(design,y,err)
    # Only near-isolated, extreme scan outliers. Leave genuine binary excursions in the residuals.
    keep=(abs(d)<max(8.,7.*sig))
    if keep.sum()<13:keep[:]=True
    coeff,scatter,dd=prefit(design[keep],y[keep],err[keep])
    return dict(day=tdby(t[keep])-REF,t=t[keep],c=c[keep],s=s[keep],pf=pf[keep],temp=temp[keep],y=y[keep],err=err[keep]),dict(
       visits=keep.sum(),removed=sum(~keep),scale=scatter,plx=coeff[4],pmra=coeff[1],pmdec=coeff[3],
       t_start=t[keep][0],t_end=t[keep][-1],template=int(use),formal_med=np.median(err[keep]),
       velocity=v,velocity_source=method,perspective_max=np.max(abs(perspective)))

def prep():
    stars=read(D/'rv_stars.csv')
    vel=load(D/'velocities.npz')
    ga=load(D/'gaia_visits.npz');hip=load(D/'hip_scans.npz')
    im=idx_by(vel['star']);ig=idx_by(ga['source_id']);ih=idx_by(hip['hip'])
    meta=by(read(D/'gaia_meta.csv'),'source_id')
    ext=by(read(D/'historical.csv'),'hip_id')
    rows=[];rv=[];astro=[];historic=[];matrices=[]
    for i,u in enumerate(stars):
        assert str(i)==u['star']
        td,y,s,ch,act,jit=rvbins(vel,im[i])
        rv.append(dict(star=np.full(len(td),i,np.int16),day=td,y=y,err=s,ch=ch.astype(np.int8),activity=act))
        tag=u['dr4'];hk=u['hip'];z=ext.get(hk,{})
        g=meta.get(tag,{})
        r=dict(star=i,host=u['host'],primary=u['primary'],main=u['main'],dr4=tag,hip=hk,msun=u['msun'],
            nights=len(td),ninst=len(set(ch)),nrv=len(im[i]),jitter=jit,err=np.median(s),span=np.ptp(td),visits=0,
            plx_catalog=g.get('parallax',''),plx_earlier=z.get('parallax_gaia',''),ast_ok=0,history=0,
            ipd=g.get('ipd_frac_multi_peak',''),ruwe=g.get('ruwe',''))
        if tag and int(g['n'])>=13:
            a,summary=calibrate(g,z,{k:v[ig[int(tag)]] for k,v in ga.items()})
            pb=number(z.get('parallax_gaia'))
            plx=summary['plx']
            agree=abs(plx/pb-1) if pb>0 else np.nan
            ok=plx>0 and summary['visits']>=13 and np.isfinite(summary['scale'])
            r.update(summary,ast_ok=int(ok),plx_gap=agree)
            if ok:
                astro.append(dict(star=np.full(len(a['t']),i,np.int16),**a))
                if hk and int(hk) in ih and len(ih[int(hk)])>=8:
                    hv=ih[int(hk)]
                    val,L,cov,B,dh,c,sn=earlier(z,g,{k:v[hv] for k,v in hip.items()})
                    if np.isfinite(np.r_[val,L,cov.flatten()]).all():
                        hist_rate=np.array([summary['pmra'],summary['pmdec']])
                        r.update(history=len(dh),motion_offset=np.linalg.norm(val+hist_rate))
                        historic.append(dict(star=np.full(len(dh),i,np.int16),day=dh,c=c,s=sn,b0=B[0],b1=B[1]))
                        matrices.append(np.r_[i,val,L,cov.ravel()])
        rows.append(r)
    for f,parts in [('al',astro),('rv',rv),('history',historic)]:
        more=dict(hm=np.array(matrices)) if f=='history' else {}
        np.savez_compressed(R/('visits_'+f+'.npz'),**{k:np.concatenate([v[k] for v in parts]) for k in parts[0]},**more)
    save(R/'windows.csv',rows)
    cold={v['host'] for v in read(D/'anchors.csv') if v['role']=='plot'}
    for body in (rows[:1167],[u for u in rows if u['host'] in cold]):
        obs=[u for u in body if u['ast_ok']]
        print(len(body),'stars',sum(x['nights'] for x in body),'nights',len(obs),'astrometric windows',
              sum(bool(t['history']) for t in obs),'historic',sum(t['visits'] for t in obs),'scans',
              sum(t['removed'] for t in obs),'removed',flush=True)
        for k in ('scale','jitter','formal_med','plx_gap','motion_offset'):
            print(k,np.round(np.nanpercentile(arr(obs,k),[10,50,90,99]),5),flush=True)

if __name__=='__main__':prep()


class Store:
    """Index the immutable data once per worker."""
    def __init__(self):
        self.rows=read(D/'rv_stars.csv')
        self.cal=read(R/'windows.csv')
        self.rv=load(R/'visits_rv.npz')
        self.al=load(R/'visits_al.npz')
        self.hip=load(R/'visits_history.npz')
        self.hist={int(v[0]):v[1:] for v in self.hip.pop('hm')}
        self.indices={id(a):idx_by(a['star']) for a in [self.rv,self.al,self.hip]}
    def at(self,table,star):
        sub=self.indices[id(table)][int(star)]
        return {k:a[sub] for k,a in table.items() if k!='star'}
    def rvdata(self,star):return self.at(self.rv,star)
    def gaia(self,star,**kwargs):
        i=int(star)
        if not int(self.cal[i]['ast_ok']):return None
        return Sky(self,i,**kwargs)

class Sky:
    """Whiten along-scan data and optionally the two earlier position components."""
    def __init__(self,store,i,with_hip=True,floor=.05,scale=1.,extra=0.,template=None):
        r=store.cal[i];a=store.at(store.al,i)
        self.meta=r;self.plx=float(r['plx']);self.n=n=len(a['day'])
        self.h=with_hip and i in store.hist
        self.err=np.hypot(scale*a['err'],extra)
        use=bool(int(r['template'])) if template is None else template
        lin=linear_al(a['t'],a['c'],a['s'],a['pf'],a['temp'],use)
        L=lin/self.err[:,None]
        y=a['y']/self.err
        self.day=a['day'];self.c=a['c'];self.s=a['s']
        if self.h:
            past=store.at(store.hip,i)
            self.day,self.c,self.s=[np.r_[a[k],past[k]] for k in ('day','c','s')]
            obs=store.hist[i]
            target,b=obs[:2],obs[2:4]
            cov=obs[4:].reshape(2,2)+np.eye(2)*floor**2
            W=np.linalg.inv(np.linalg.cholesky(cov))
            self.hist=W@np.stack([past['b0'],past['b1']])
            LH=np.zeros((2,L.shape[1]))
            LH[0,:2]=[1./b[0],-1.]
            LH[1,2:4]=[1./b[1],-1.]
            L=np.vstack([L,W@LH])
            y=np.r_[y,W@target]
        self.L=L;self.Q=basis(L)
        self.raw=y
        self.data=project(self.Q,y)
    def whiten(self,x):
        shp=(self.n,)+(1,)*(x.ndim-1)
        raw=x[:self.n]/self.err.reshape(shp)
        if self.h:
            raw=np.concatenate((raw,np.tensordot(self.hist,x[self.n:],axes=([1],[0]))))
        return raw
    def response(self,x):
        return project(self.Q,self.whiten(x))
    def vectors(self,p,e,w,phase,whiten=True):
        t=self.day if np.ndim(p)==0 else self.day[:,None]
        x,y,_=orbital(t,p,e,w,phase)
        c=self.c if x.ndim==1 else self.c[:,None]
        s=self.s if x.ndim==1 else self.s[:,None]
        # Orbit is the sum of (1,ci) multiplied by cos(node) and sin(node).
        out=np.column_stack([x*c,x*s,y*s,-y*c])
        z=self.response(out) if whiten else out
        return z.reshape((len(z),4,-1))
