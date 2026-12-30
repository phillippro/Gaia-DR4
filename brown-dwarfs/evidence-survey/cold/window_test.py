"""Check a suspicious sky clock against independent CCD splits, flags,
background, simultaneous light, scan direction and variability-induced
motion. Same transit data throughout. A detector split is an internal
consistency check, and cannot by itself validate the time dependence.
"""
from faint_scan import *
from scipy.stats import f as ftest
from scipy.special import roots_legendre
from collections import defaultdict
PSTAR=1./float(CAT[systems['w27']['b_id']]['astro_circ_freq'])
WIN=HERE/'windows'
def read(key,source):
    base=WIN/source
    scans,drop=epochs(key,'core')
    tab={r['transit_id']:r for r in vf.rd(base/'visits.csv')if r['key']==key and r['body']=='B'}
    g=defaultdict(list)
    for r in vf.rd(base/'strips.csv'):
        if r['key']==key and r['body']=='B':g[r['transit_id']].append(r)
    x=[tab[z['transit_id']]for z in scans];a=[g[q['transit_id']]for q in scans]
    assert all(s['transit_id']==v['transit_id']and len(t)==int(v['n'])for s,v,t in zip(scans,x,a))
    return scans,x,a
def values(d,k):
    return np.array([float(r.get(k)or 'nan')for r in d])
def rebuild(scans,groups,select,nmin=2):
    new=[]
    for s,group in zip(scans,groups):
        h=[r for r in group if select(r)]
        if len(h)<nmin:continue
        d=dict(s);w=values(h,'err')**-2
        for a,b in [('u','u'),('v','v'),('y','y'),('cf','colour'),('time','day')]:
            d[b]=np.average(values(h,a),weights=w)
        d['t']=d['day']-7.5*Y
        d['n']=len(h);d['formal']=w.sum()**-.5
        d['chi']=w@((values(h,'center')-np.average(values(h,'center'),weights=w))**2)/max(1,len(h)-1)
        d['scaled']=d['formal']*np.sqrt(max(1.,d['chi']))
        new.append(d)
    return new
def clean_g(r):
    return bool(r.get('photflag')) and not int(r['photflag'])&511 and float(r.get('sflux')or 'nan')>0.
def splits():
    j=lambda r:int(r['j'])
    return [('all_ccd',lambda r:True),('first',lambda r:1<=j(r)<=4),('last',lambda r:j(r)>=5),
            ('odd',lambda r:j(r)%2==1),('even',lambda r:j(r)>0 and j(r)%2==0),
            ('both_flags',lambda r:clean_g(r)and int(r['flag'])==0 and r.get('imflag')=='0'),
            ('astro_clear',lambda r:int(r['flag'])==0),('phot_clear',clean_g),
            ('low_edge',lambda r:abs(float(r.get('shear')or 'nan'))<1.5)]
def sca(x):
    return (x-np.median(x))/max(1.e-10,1.4826*np.median(abs(x-np.median(x))))
def cuts(d):
    V=lambda k:values(d,k)
    g=V('g_clean');ng=(V('g_used')>=3)&np.isfinite(g)
    bp=V('bp_ok')==1;rp=V('rp_ok')==1
    good=bp&rp;full=V('g_rej')==0
    m=V('sky');s=V('shear');c=V('rp_untreated_contaminating')
    t=np.where(ng,g,np.nan)
    med=np.nanmedian(t)
    hi=np.isfinite(c)
    l=[('core',np.ones(len(d),bool)),('both_XP',good),('rp_flags',rp),
       ('g_flags',full),('g_XP',good&full),('phot_good',ng&(abs(g-med)<=2.*V('g_sigma'))),
       ('rm_extreme',(abs(V('rp_flux'))<5000.) | ~np.isfinite(V('rp_flux'))),
       ('image_clear',V('same_flags')==1),('edge_clear',abs(s)<.8),('low_sky',m<=np.nanquantile(m,.75)),
       ('high_sky',m>np.nanquantile(m,.5)),('first_sky',m<=np.nanquantile(m,.5)),
       ('fov1',V('fov')==1),('fov2',V('fov')==2),('row_lo',V('row')<=3),('row_hi',V('row')>3)]
    if hi.sum()>=20:l.append(('xp_lower',hi&(c<=np.nanquantile(c,.75))))
    for j in range(1,8):l.append(('minus_row'+str(j),V('row')!=j))
    return l
def extras(t,u,v,y,e,J,d):
    V=lambda k:values(d,k)
    ones=np.ones(len(t),bool)
    def safe(x,mask=None):
        if mask is None:mask=np.isfinite(x)
        r=np.zeros(len(x));idx=mask&np.isfinite(x)
        if idx.sum()>=4:r[idx]=np.clip(sca(x[idx]),-4.,4.)
        return r
    def vim(k):
        # With one variable source on a static blend, the centroid shift
        # is proportional to the inverse measured flux. Use both axes.
        a=V(k);ok=(V('g_used')>=3)&(a>0.)
        x=np.where(ok,1./np.where(ok,a,1.),np.nan)
        w=safe(x)
        return np.c_[u*w,v*w]
    g=V('g_clean')
    colour=safe(V('rp_flux')/np.maximum(g,.01),(V('rp_ok')==1)&(g>0.))
    delta=np.c_[colour*J[:,5],colour]
    sky=safe(np.log(np.maximum(.001,V('sky'))))
    shear=safe(V('shear'));sg=V('fov')-1.5
    theta=np.arctan2(u,v)
    crowd=safe(np.log(np.maximum(1.,V('rp_untreated_contaminating'))))
    sc=np.column_stack([f(j*theta)for j in (3,5)for f in (np.sin,np.cos)])
    rows=np.column_stack([V('row')==i for i in range(1,8)]).astype(float)
    det=np.c_[sg,V('zeta'),V('ac_rate'),V('ac_rate')**2,shear,sky,sky*sg]
    return [('g_motion',vim('g_clean')),('g_official',vim('g_flux')),('g_median',vim('g_med')),
      ('g_colour',np.c_[vim('g_clean'),delta]),('colour',delta),('sky',np.c_[sky,sky*sg,shear]),
      ('background',np.c_[sky,crowd,sky*sg,crowd*sg]),('detector',det),('K35',sc),
      ('field_rows',np.c_[rows,sg]),('combined',np.c_[sc,det,vim('g_clean'),delta])]
def shrink(J,D):
    # Retain only directions independent of the original astrometry.
    U=np.linalg.qr(J)[0]
    G=D-U@(U.T@D)
    Q,s,V=np.linalg.svd(G,full_matrices=False)
    return np.c_[J,Q[:,s>1.e-7]]
def terms(t,u,v,p):
    return plane(np.array([1./p]),t,u,v)[0]
def quads(J,y,s,D,n):
    # Integrate over the full normalized common dispersion prior. At a
    # given jitter the signal prior is independent N(0,sigma^2) per
    # coefficient. The nuisance determinant cancels only after weighting.
    U=np.linalg.qr(J,mode='complete')[0][:,J.shape[1]:]
    var,W=np.linalg.eigh(U.T@(U*s[:,None]**2));P=W.T@U.T
    assert min(var)>0.
    a=P@y;x=P@D
    v,b=roots_legendre(n)
    S=var[None,:]+(.006*np.exp(4.5*(v+1.)))[:,None]**2
    L=np.log(b*.5)-.5*(np.log(S)+a[None,:]**2/S).sum(1)
    b=L-logsumexp(L);R=(a/S)@x
    H=np.einsum('na,ni,nj->aij',(1./S).T,x,x,optimize=True)
    factors={}
    for h,k in [(.25,'025'),(1.,'100')]:
        M=np.eye(4)+h*h*H
        z=.5*(h*h*np.sum(np.linalg.solve(M,R[:,:,None])[:,:,0]*R,1)-np.linalg.slogdet(M)[1])
        factors[k]=logsumexp(b+z)
    return factors
def fit(scans,d,label,kind,adj=None):
    t,u,v,y,s,J,m=readout(scans,'core',0)
    j0=jitter(J,y,s);L,Z,X=projector(J,y,s,j0)
    D=terms(t,u,v,PSTAR);y0=Z@y;B=Z@D
    gain0=np.linalg.norm(orth(B).T@y0)**2
    if adj is not None:
        A=shrink(J,adj)
        if A.shape[1]==J.shape[1] or len(y)<A.shape[1]+10:return
    else:A=J
    j=jitter(A,y,s);L,W,X=projector(A,y,s,j)
    c=W@D;r=W@y;beta=np.linalg.lstsq(c,r,rcond=None)[0]
    D2=c.T@c;rhs=c.T@r
    axis=spectral(beta);gain=rhs@beta;dim=len(r)
    assert dim>=8 and gain>=-1.e-7
    R0=projector(A,y,s,j0)[1]
    q=R0@y;g=np.linalg.norm(orth(R0@D).T@q)**2
    p0=ftest.sf((dim-4.)*.25*g/max(1.e-12,q@q-g),4,dim-4)
    one=quads(A,y,s,D,96);two=quads(A,y,s,D,160)
    err=max(abs(one[k]-two[k])for k in one)
    for nquad in (256,384,640,960):
        if err<1.e-5:break
        one,two=two,quads(A,y,s,D,nquad)
        err=max(abs(one[k]-two[k])for k in one)
    assert err<1.e-5,(label,err)
    up=dict(n=len(y),n_ccd=sum(int(x['n'])for x in scans),test=label,kind=kind,dof=dim,p=PSTAR,
            jitter=j,unadjusted=gain0,added=dim*-1+len(y)-J.shape[1],adjustment_gain=y0@y0-q@q,
            fixedjitter_gain=g,tail=p0,chi=gain,axis=axis,logZ025=two['025'],logZ100=two['100'],rule=err,
            cosE=beta[0],sinE=beta[1],cosN=beta[2],sinN=beta[3])
    F=freqset();M,chi=trial(t,u,v,W,y,F)
    result,ix=optimize(t,u,v,W,y,F,chi,10.,300.)
    up.update(best=result['period'],best_gain=result['peak'],best_axis=result['axis'],span=np.ptp(t))
    return up
def difference(scans,a,b,items):
    # Compare fitted orbital coefficients for disjoint CCD subsets
    # and for disjoint transit sets. Formal consistency only.
    out=[]
    for left,right in [(a,b)]:
        rec=[]
        for side in (left,right):
            t,u,v,y,s,J,_=readout(side,'core',0)
            j=jitter(J,y,s);W=projector(J,y,s,j)[1];D=W@terms(t,u,v,PSTAR)
            cov=np.linalg.inv(D.T@D);beta=cov@D.T@(W@y);rec.append((cov,beta))
        x,y=rec;v0=x[1]-y[1];sig=v0@np.linalg.solve(x[0]+y[0],v0)
        from scipy.stats import chi2
        out.append(dict(left=items[0],right=items[1],n1=len(a),n2=len(b),difference=sig,p=chi2.sf(sig,4),
                      max_left=spectral(x[1]),max_right=spectral(y[1]),dot=x[1]@y[1]/np.linalg.norm(x[1])/np.linalg.norm(y[1])))
    return out
def apply(k,path,data):
    start=monotonic()
    scans,aux,cc=read(k,data)
    out=[];comp=[];pool={};notes=[]
    def run(label,kind,v,adj=None):
        if len(v)<20 or len(v)<=10+6:return
        q=fit(v,aux,label,kind,adj)
        if q is not None:out.append(dict(key=k,**q));pool[label]=v
    for label,keep in cuts(aux):
        if k!='w27' and (label.startswith('minus')or label in ('first_sky','high_sky','row_lo','row_hi')):continue
        sk=[r for r,m in zip(scans,keep)if m]
        run(label,'visits',sk)
    for label,fn in splits():
        v=rebuild(scans,cc,fn)
        if label=='all_ccd':
            assert max(abs(float(u['y'])-float(v['y']))for u,v in zip(v,scans))<.002
        run(label,'ccd',v)
    if len(scans)>=20:
        t,u,v,y,s,J,_=readout(scans,'core',0)
        for label,A in extras(t,u,v,y,s,J,aux):
            run(label,'adjust',scans,A)
    for a,b in [('first','last'),('odd','even'),('fov1','fov2'),('row_lo','row_hi'),('first_sky','high_sky')]:
        if a in pool and b in pool:
            comp+=[dict(key=k,**r)for r in difference(scans,pool[a],pool[b],(a,b))]
    path=WIN/path;path.mkdir(exist_ok=True)
    if out:vf.save(path/f'fit_{k}.csv',out)
    if comp:vf.save(path/f'compare_{k}.csv',comp)
    print(k,len(scans),len(out),len(comp),monotonic()-start,[(r['test'],round(r['chi'],2),round(r['best'],2))for r in out],flush=True)
if __name__=='__main__':
    tag,source,keys=sys.argv[1:4];k=keys.split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    apply(k,tag,source)

