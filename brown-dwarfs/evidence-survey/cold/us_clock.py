"""Independent checks of the fast and slow modulation in USco 1610.

Preserve unknown phases between surveys. Test fixed periods and the
local frequency windows separately. The period selection took place in
K2. A blind 0.20-1.20 day test there uses the full valid K2 span.
"""
from us_bls import *
from scipy.interpolate import BSpline
import zlib
DEST=K/'periods'
P0=.5338230038345682;PS=12.2019
def spline(t,step):
    z=np.arange(t.min()-step,t.max()+step*2.,step)
    return BSpline.design_matrix(t,np.r_[[z[0]]*3,z,[z[-1]]*3],3).toarray()
def space(key):
    r={}
    if key.startswith('G'):
        s=key[1];band=key[2:]or 'g'
        g=[r for r in rd(P/'input/epoch_flux.csv')if r['key']=='w34'and r['body']==s and r[band+'_bjd']and r[band+'_flux_error']]
        t,y,e=np.array([[float(v[band+'_'+k])for v in g]for k in ('bjd','flux','flux_error')])
        t=t-2454833.
        u=np.isfinite(t+y+e)&(e>0.)
        if band!='g':u&=(np.abs(y-np.median(y))<5.*mad(y))
        ix=np.flatnonzero(u);ix=ix[t[ix].argsort()]
        t,y,e=t[ix],y[ix],e[ix]
        # Keep the independent epochs; only a within-visit test absorbs
        # the slow variation using offsets for groups of adjacent rows.
        if s=='A':e=np.ones_like(e)
        else:e=np.hypot(e,5.)
        return t,y,e,r
    if key.startswith('T'):
        with np.load(K/'tess.npz')as q:
            t=q['t']+2167.;a=q['a'];b=q['delta'];x=q['y'].astype(float).reshape(-1,121)
            xp,yp=np.meshgrid(np.arange(11),np.arange(11));xx=xp.ravel();yy=yp.ravel()
            const=(xx>=3)&(xx<=7)&(yy>=3)&(yy<=7)
            sky=(np.hypot(xx-a[0],yy-a[1])>2.9)&(med(x,0)<60.)
            bg=med(x[:,sky],axis=1)
            d=x-bg[:,None];mask=q['m'].ravel()
            vals={'sap':q['sap'],'pdc':q['pdc'],'core':d[:,mask].sum(1),'peak':d[:,60],
                  'wing':d[:,const].sum(1),'field':d[:,4:6].sum(1),'sky':bg}
            y=vals[key[1:]]
            r['pos']=q['pos'];r['field']=np.column_stack([bg,d[:,4:6].sum(1)])
            # For a sky or background-star control exclude that same
            # measurement from its nuisance predictors.
            if key=='Tsky':r['field']=x[:,4:6].sum(1)[:,None]
            if key=='Tfield':r['field']=bg[:,None]
        ok=np.isfinite(y+t)
        return t[ok],y[ok],np.ones(ok.sum()),{k:u[ok]for k,u in r.items()}
    mode,key2=key.split('_')
    t,y,e=get(mode,key2)
    with np.load(TEMP/f'curve_null6.npz')as q:
        t0=q['t'];z=q['pos']
    r.update(pos=z[np.searchsorted(t0,t)])
    if key2=='total':e=np.ones_like(t)
    else:e=np.hypot(e,med(e))
    return t,y,e,r
def bases(t,e,info,kind,choice,fast):
    x=np.ones((len(t),1))
    if fast and kind!='G':x=spline(t,1.15)
    elif choice=='visit':
        groups=np.cumsum(np.r_[0,np.diff(t)>1.])
        x=np.eye(groups.max()+1)[groups]
    if choice=='detector':
        p=info['pos']
        p=np.where(np.isfinite(p),p,np.nanmedian(p,axis=0));x0,y0=center(p,0).T
        x=np.column_stack([x,x0,y0,x0**2,x0*y0,y0**2,x0**3,y0**3])
        if 'field'in info:x=np.column_stack([x,center(info['field'],0)])
    if choice=='time':
        z=2.*np.pi*(t-np.mean(t))[:,None]/np.array([.245,.245/2.,.245/3.,.245/4.])[None]
        x=np.column_stack([x,np.cos(z),np.sin(z)])
    f=e/np.median(e)
    k=x/f[:,None];k=k[:,np.linalg.norm(k,axis=0)>0.]
    u,d,_=np.linalg.svd(k/np.linalg.norm(k,axis=0),full_matrices=False)
    return u[:,d>d[0]*1.e-8],f
def regress(t,y,err,info,kind,choice,fast):
    X,w=bases(t,err,info,kind,choice,fast)
    y0=y/w
    z=y0-X@(X.T@y0)
    # Winsorize isolated discrepant points in the nuisance residual.
    if kind!='G':
        z=np.clip(z,-6.*mad(z),6.*mad(z))
        z=z-X@(X.T@z)
    return X,w,z
def bank(t,w,X,f):
    phase=(t-t.mean())[:,None]*f[None,:]*(2.*np.pi)
    a=np.stack([np.cos(phase),np.sin(phase)],axis=2).reshape(len(t),-1)/w[:,None]
    v=a-X@(X.T@a)
    v=v.T.reshape(-1,2,len(t))
    C=np.linalg.inv(v@v.transpose(0,2,1));q=np.linalg.cholesky(C)
    A=q.transpose(0,2,1)@v
    assert np.max(abs(A@A.transpose(0,2,1)-np.eye(2)))<1.e-6
    return A,q
def sample(t,X,w,z,block,J,nrng,kind):
    if kind=='G':
        # Consecutive transits from the same visit share the multiplier.
        g=np.cumsum(np.r_[0,(np.diff(t)>1.).astype(int)])
    else:g=np.floor((t-t[0])/block).astype(int)
    rng=np.random.default_rng(nrng)
    mat=2*rng.integers(0,2,size=(g.max()+1,J))-1.
    Y=mat[g]*z[:,None]
    Y-=X@(X.T@Y)
    return np.column_stack([z,Y])
def test(key,choice,window,N):
    t,y,e,r=space(key)
    kind='T'if key[0]=='T'else ('G'if key[0]=='G'else 'K')
    fast=window!='rotation'
    X,w,z=regress(t,y,e,r,kind,choice,fast)
    seed=zlib.crc32(f'GA_{key}_{choice}_{window}_{N}'.encode())
    level=1.21 if fast else 3.7
    Y=sample(t,X,w,z,level,N,seed,kind)
    d0=np.einsum('ij,ij->j',Y,Y)
    assert min(d0)>1.e-12
    lo,hi={'narrow':(.531,.537),'rotation':(11.50,12.95),'search':(.2,1.2)}[window]
    target=P0 if fast else PS
    n=int(np.ceil((1./lo-1./hi)*np.ptp(t)*12.))+1
    f=np.r_[1./target,np.linspace(1./hi,1./lo,n)]
    scores=np.zeros((len(f),len(d0)),dtype='f4');c=[]
    for j in range(0,len(f),160):
        a=h=slice(j,j+160);A,R=bank(t,w,X,f[a])
        H=A.reshape(-1,len(t))@Y
        scores[h]=(H[0::2]**2+H[1::2]**2)/d0[None]
        c.append((R@H[:,0].reshape(-1,2,1))[:,:,0])
    c=np.vstack(c)
    top=scores.max(0);j=scores[:,0].argmax()
    coeff=c[j]
    q=dict(key=key,choice=choice,window=window,n=len(t),span=np.ptp(t),t0=t.mean(),median=med(y),dof=len(t)-X.shape[1],
        sd=mad(z*w),seed=seed,trials=N,pfix=target,nf=len(f),ampfix=np.linalg.norm(c[0]),powfix=scores[0,0],
        p_single=(1+(scores[0,1:]>=scores[0,0]).sum())/(N+1.),period=1./f[j],amp=np.linalg.norm(coeff),power=top[0],
        p_window=(1+(top[1:]>=top[0]).sum())/(N+1.),cos0=c[0,0],sin0=c[0,1],cos=coeff[0],sin=coeff[1])
    # Report the slow response of an independent TESS reference and
    # Gaia's unblended G. No automatic phase connection to K2 is imposed.
    print(key,choice,window,len(t),*[round(float(q[u]),6)for u in ['period','amp','power','p_window','ampfix','p_single']],flush=True)
    return q
def main():
    key=sys.argv[1].split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    kind='T'if key[0]=='T'else ('G'if key[0]=='G'else 'K')
    out=[]
    N=int(sys.argv[2])
    for window in ['narrow','rotation']+(['search']if kind=='K'and key in ('null6Cov_core','null6Cov_total','richCov_core','shieldCov_core')else []):
        choices=['raw','visit']if kind=='G'and window!='rotation'else (['raw']if kind=='G'else ['raw','detector'])
        if kind=='K'and window=='narrow':choices+=['time']
        for choice in choices:
            out.append(test(key,choice,window,N if window!='search'else min(1023,N)))
    DEST.mkdir(exist_ok=True)
    save(DEST/f'period_{key}.csv',out)
if __name__=='__main__':main()
