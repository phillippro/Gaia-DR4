"""Re-fit the 1D Gaia samples independently of the official centroids.

These are approximate line spread functions. No Gaia internal profile,
time calibration or gate model is assumed available. The archived
position supplies a starting value and the mask, never a second datum.
Estimate the *shape* on other visits only, then infer each source centre
from intensity samples. Compare with the official extraction on an
identical set of CCDs. All shapes are in sample space, after binning.
"""
from window_test import *
from scipy.optimize import least_squares
from scipy.special import erf,gammaln
from types import SimpleNamespace
def clean_af(c):
    return (c.get('length')=='12' and clean_g(c) and int(c['flag'])==0
            and c['imflag']=='0' and 2<=int(c['j'])<=9)
def pack(key='w27',source='one',band='all',mask='all'):
    scans,x,g=read(key,source)
    pick=dict(splits())[band if band!='all'else 'all_ccd']
    keep=[[a for a in v if clean_af(a)and pick(a)]for v in g]
    if mask!='all':
        shear=abs(values(x,'shear'))
        if mask=='flat':cut=shear<3.
        elif mask=='calm':cut=shear<1.
        elif mask=='omit':cut=np.array([r['transit_id']!='88752530242970139'for r in x])
        elif mask=='pre':cut=values(scans,'t')<0.
        elif mask=='post':cut=values(scans,'t')>=0.
        elif mask=='half1':cut=np.arange(len(scans))%2==0
        elif mask=='half2':cut=np.arange(len(scans))%2==1
        elif mask in ('fov1','fov2'):cut=values(x,'fov')==int(mask[-1])
        elif mask=='perp':
            cut=abs(values(scans,'u')*(-18405.48)+values(scans,'v')*16912.78)>4000.
        else:raise ValueError(mask)
        keep=[a if v else [] for a,v in zip(keep,cut)]
    i=np.array([j for j,z in enumerate(keep)for a in z])
    rows=[q for z in keep for q in z]
    Y0=np.stack([values(rows,'s'+str(k))for k in range(12)],axis=1)
    y=values(rows,'y');pixel=values(rows,'pixel');width=values(rows,'width')
    ref=values(rows,'start')-values(rows,'center')+y
    assert max(abs(ref+pixel*width-y))<1.e-7
    t=(values(rows,'time')-7.5*Y)*(1.-vf.LB)
    origin=np.arange(12)[None,:]-pixel[:,None]
    edge=np.median(Y0[:,[0,1,10,11]],1)
    # Hold the weight fixed during a position fit. Avoid using observed
    # counts at the peak as inverse-variance weights for the same samples.
    variance=np.maximum(1.,edge[:,None])+25.+710.*shape(origin,.69,2.8)[0]
    q=SimpleNamespace(samples=Y0,sig=np.sqrt(variance),x=origin,edge=edge,
         y=y,pixel=pixel,width=width,ref=ref,t=t,u=values(rows,'u'),v=values(rows,'v'),
         c=values(rows,'cf'),pf=values(scans,'pf')[i],j=values(rows,'j').astype(int),
         row=values(x,'row')[i],fov=values(x,'fov')[i],sky=values(x,'sky')[i],
         i=i,scans=scans,aux=x,cc=keep,raw=rows,key=key,band=band)
    assert np.isfinite(q.x+Y0).all() and min(np.bincount(i,minlength=len(scans)))>=0
    return q
def shape(x,w,beta):
    if np.all(beta==0.):
        a=(x-.5)/w;b=(x+.5)/w
        val=.5*(erf(b/np.sqrt(2.))-erf(a/np.sqrt(2.)))
        grad=(np.exp(-.5*a*a)-np.exp(-.5*b*b))/(np.sqrt(T)*w)
    else:
        denom=1.+(x/w)**2/(2.*beta)
        # Parametrise with the curvature width, normalise the continuous
        # function so that flux has comparable numerical units.
        a=np.exp(gammaln(beta)-gammaln(beta-.5))/(w*np.sqrt(T*beta))
        val=a*denom**(-beta)
        grad=val*x/(w*w*denom)
    return val,grad
def bg(X,tilt):
    t=[np.ones_like(X)]
    if tilt:t.append(np.broadcast_to(np.arange(X.shape[1])-(X.shape[1]-1.)/2.,X.shape))
    return np.stack(t,axis=2)
def linear(y,v,wt):
    M=v*wt[:,:,None]
    A=np.linalg.qr(M,mode='reduced')[0]
    H=A.transpose(0,2,1)
    z=y*wt
    coeff=np.linalg.solve(H@M,(H@z[:,:,None]))[:,:,0]
    r=z-np.einsum('ijk,ik->ij',M,coeff)
    return r,coeff,A
def learn(q,which,kind,tilt=False):
    y=q.samples[which];x=q.x[which];wt=1./q.sig[which]
    A=bg(x,tilt)
    def res(p):
        w=p[0];beta=p[1] if kind=='free'else {'core':1.6,'moffat':2.5,'gauss':0.}.get(kind,2.5)
        v,h=shape(x,w,beta)
        R,_,_=linear(y,np.concatenate([v[:,:,None],A],2),wt)
        return R.ravel()
    fixed=kind!='free'
    po=[.70]if fixed else [.67,2.8]
    box=([.4],[1.15])if fixed else ([.4,1.15],[1.15,12.])
    z=least_squares(res,po,bounds=box,loss='soft_l1',f_scale=1.5)
    assert z.success
    return z.x[0],(z.x[1] if not fixed else {'core':1.6,'moffat':2.5,'gauss':0.}[kind])
def calibrate(q,kind,tilt):
    # Scan folds alternate chronologically after duplicate removal.
    w,b=np.empty((2,len(q.i)))
    folds=np.unique(q.i,return_inverse=True)[1]%2
    for j in range(2):
        m=folds==j;wj,bj=learn(q,~m,kind,tilt)
        w[m]=wj;b[m]=bj
    return w[:,None],b[:,None]
def evaluate(q,w,b,tilt,offset,obs=None,ret=False):
    x=q.x-offset[:,None];profile,dp=shape(x,w,b)
    A=np.concatenate([profile[:,:,None],bg(x,tilt)],2)
    wt=1./q.sig
    r,f,Q=linear(q.samples if obs is None else obs,A,wt)
    if not ret:return np.sum(r*r,1)
    n=A.shape[2]
    G=dp*wt
    G=G-(Q@(Q.transpose(0,2,1)@G[:,:,None]))[:,:,0]
    s2=np.sum(r*r,1)/(x.shape[1]-n-1)
    err=np.maximum(1.e-12,np.sqrt(np.sum(G*G,1))*abs(f[:,0]))**-1
    H=np.concatenate([A,dp[:,:,None]*f[:,0,None,None]],2)*wt[:,:,None]
    cov=np.linalg.inv(H.transpose(0,2,1)@H)
    assert np.max(abs(np.sqrt(cov[:,-1,-1])-err))<1.e-6
    return f,err,np.sqrt(cov[:,0,0]),s2,cov[:,0,-1]/(err*np.sqrt(cov[:,0,0]))
def estimate(q,w,b,tilt=False,obs=None,start=0.):
    # Global coarse search within ±1.2 samples of the catalogue location,
    # followed by vectorised golden section refinement of all windows.
    def cost(z):return evaluate(q,w,b,tilt,z,obs)
    grid=np.linspace(-1.2,1.2,13)+start
    init=grid[np.argmin(np.stack([cost(np.full(len(q.y),a))for a in grid]),0)]
    lo=init-.205;hi=init+.205
    u=.5*(3.-np.sqrt(5.))
    for _ in range(33):
        d=hi-lo
        a=lo+u*d;z=hi-u*d
        yes=cost(a)<cost(z)
        lo=np.where(yes,lo,a)
        hi=np.where(yes,z,hi)
    off=(lo+hi)*.5
    f,s,sf,chi,rho=evaluate(q,w,b,tilt,off,obs,True)
    return off,f,s,sf,chi,rho
def validate(q,w,b,tilt):
    off=np.linspace(-.63,.57,len(q.y))
    c=shape(q.x-off[:,None],w,b)[0]
    y=705.*c+q.edge[:,None]+int(tilt)*np.linspace(-16.,16.,12)
    pos,f,s,sf,chi,rho=estimate(q,w,b,tilt,y,start=-.10)
    v=max(abs(off-pos)*q.width)
    G,H=shape(q.x,w,b)
    deriv=(shape(q.x-.00001,w,b)[0]-shape(q.x+.00001,w,b)[0])/.00002
    j=np.max(abs(deriv-H))
    assert j<1.e-6 and v<.0001 and max(abs(f[:,0]-705.))<.0001,(j,v)
    return v,j
def reduce(q,w,b,tilt,verification=True):
    off,f,s,sf,bad,rho=estimate(q,w,b,tilt)
    err,jac=validate(q,w,b,tilt)if verification else (0.,0.)
    keep=(f[:,0]>0.)&(s>0.)&(s<.6)&(abs(off)<1.2)
    rows=[]
    for j,r in enumerate(q.raw):
        x=dict(key=q.key,transit_id=r['transit_id'],j=r['j'],fov=q.fov[j],row=q.row[j],use=int(keep[j]),
           law_w=w[j,0],beta=b[j,0],flux=f[j,0],flux_unc=sf[j],amplitude=r['flux'],shift=off[j]*q.width[j],
           y=q.ref[j]+(q.pixel[j]+off[j])*q.width[j],err=s[j]*q.width[j],bkg=f[j,1],rho=rho[j],chi=bad[j],
           old_y=q.y[j],old_err=r['err'],sky=r['sky'])
        if tilt:x['gradient']=f[j,2]
        rows.append(x)
    return rows,err,jac
def aggregate(q,rows,method):
    data=[[]for _ in q.scans]
    for k,(prior,z) in enumerate(zip(q.raw,rows)):
        if not z['use']:continue
        x=dict(prior)
        if method!='archive':
            x['y']=z['y'];x['center']=float(prior['center'])+z['shift']
            if method!='arch_errors':
                x['err']=z['err']*(np.sqrt(max(1.,z['chi']))if method=='inflate'else 1.)
        data[q.i[k]].append(x)
    return rebuild(q.scans,data,lambda v:True)
def run(case,base,band,key='w27',source='one'):
    kind=case.split('_')[0];tilt=case.endswith('tilt')
    q=pack(key,source,band)
    count=len(q.raw)
    if key=='w27'and band=='all':assert count==496
    w,b=calibrate(q,kind,tilt)
    rows,err,jac=reduce(q,w,b,tilt)
    data=[]
    for meth in ['archive','same','arch_errors','inflate']:
        scans=aggregate(q,rows,meth)
        if len(scans)<20:continue
        fitrow=fit(scans,[],case,meth)
        data.append(dict(key=key,band=band,**fitrow,input=count,used=sum(x['use']for x in rows),
            validation=err,deriv=jac,flux=np.median(values(rows,'flux')),medchi=np.median(values(rows,'chi')),
            shift=np.median(values(rows,'shift')),rms=np.std(values(rows,'shift')),
            w0=w.min(),w1=w.max(),beta0=b.min(),beta1=b.max()))
    dst=WIN/base;dst.mkdir(exist_ok=True)
    name=f'{key}_{band}_{case}.csv'
    vf.save(dst/('summary_'+name),data)
    vf.save(dst/('sample_'+name),rows)
    print(case,band,key,err,jac,[(k['kind'],k['chi'],k['axis'],k['best'])for k in data],flush=True)
if __name__=='__main__':
    name,cases,bands=sys.argv[1:4]
    v=cases.split(',');b=bands.split(',')
    j,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(v))
    run(v[i],name,b[j])
