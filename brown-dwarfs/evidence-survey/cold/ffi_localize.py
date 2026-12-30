"""Measure where the coherent TESS signals fall relative to the Gaia stars.

Project the same time contrasts on competing spatial responses. Keep
the individual phase and amplitude in each sector and the linear
responses to time blocks for sector-level and pooled checks. The two
cadence products share photons and remain separate throughout.
"""
from ffi_extract import *
from types import SimpleNamespace
from collections import defaultdict
M=OUT/'mapping'
MODES={'plane':3,'motion':5,'shape':8}
TESTS=('rot','fast','ztf','box','tce')
def project(g,form):
    H=g['H'];s=g['sigma'];n=int(g['nsource'])
    # The first four columns are A, B, C and D. Other nearby sources
    # can vary. Test one source at a time, then fit all four together.
    A=H[:,:4];N=H[:,4:n+MODES[form]]
    F=np.column_stack((A,N))
    R,sv,err=projector(F,s)
    f=g['position'];d=f[1]-f[0]
    L=d/np.linalg.norm(d);U=np.array([L,[-L[1],L[0]]])
    off=(f-f[0])@U.T
    p=spline_filter(g['prf'],order=3);z=g['shape']
    model=lambda move:response(p,f[[0]]+move,z)[:,0]
    diff=np.max(abs(model([0.,0.])-A[:,0]))
    assert diff<1.e-7,diff
    dA=np.column_stack([(model(.002*e)-model(-.002*e))/.004 for e in U])
    V=np.column_stack([A[:,0],dA,N])
    # A free local position in a linear differential approximation.
    linear,sv0,ver=projector(V,s)
    Q=np.linalg.qr(N/s[:,None],mode='reduced')[0]
    Z=A/s[:,None];Z-=Q@(Q.T@Z)
    G=Z.T@Z
    norm=np.sqrt(np.diag(G))
    W=(Z/norm).T/s
    # Simultaneous fluxes, normalized template projections and a
    # first-order centroid relative to A along and across A-to-B.
    T=np.vstack([R[:4],W,linear[:3]])
    check=np.max(abs(T[:4]@A-np.eye(4)))
    assert check<1.e-6 and max(abs((T@N).ravel()))<1.e-5
    return SimpleNamespace(rot=U,pos=off,H=A,N=N,p=p,z=z,R=T,w=norm,
             sv=min(sv,sv0),err=max(ver,err,diff,check),cors=G/np.outer(norm,norm),
             sigma=s,ap=g['ap'],origin=f[0],flux=g['flux'],Q=Q)
def combine(d,idx,t,noise):
    m=d['amplitude'][idx]@t.R.T
    V=d['tcov'][idx][:,idx]
    # The location has a phase and a quadrature amplitude. Keep their
    # covariance. Alternative time-noise estimates use block scores.
    inv=np.linalg.inv(np.linalg.cholesky(V))
    B=(d[noise][idx]@t.R.T).transpose(1,0,2)
    y=inv@m;rho=np.einsum('ij,bjk->bik',inv,B)
    return m,V,B,y,rho
def loc_grid(d,t,idx):
    # True PRF response, evaluated on a common grid of offsets relative
    # to A. Include B, C and D as separate point hypotheses elsewhere.
    x=np.arange(-16,17)*.042
    dims=np.array(np.meshgrid(x,x)).reshape(2,-1).T
    loc=t.origin+dims@t.rot
    H=response(t.p,loc,t.z)/t.sigma[:,None]
    H-=t.Q@(t.Q.T@H);H/=np.linalg.norm(H,axis=0)
    V=d['tcov'][idx][:,idx]
    B=np.linalg.solve(np.linalg.cholesky(V),d['amplitude'][idx])
    score=np.sum(((B/t.sigma)@H)**2,axis=0)
    return dims,score
def compute():
    info=[];sectors=[];bank=defaultdict(dict);acc=defaultdict(list);maps={}
    for item in rd(M/'models.csv'):
        sector=int(item['sector']);source=item['source'];method=item['method']
        key=f'{sector}_{source}_{method}'
        with np.load(M/f'contrasts_{key}.npz')as f:d={k:f[k]for k in f.files}
        n=len(d['labels'])
        for model in MODES:
            t=project(d,model)
            meta=dict(sector=sector,source=source,method=method,model=model)
            g=dict(**meta,singular=t.sv,check=t.err)
            for k,i in zip('ABCD',range(4)):
                g[k+'_x'],g[k+'_y']=t.pos[i];g[k+'_flux']=t.flux[i];g[k+'_ap']=t.ap@t.H[:,i]
                g[k+'_corrA']=t.cors[i,0];g[k+'_corrB']=t.cors[i,1]
            info.append(g)
            for name in TESTS:
                idx=np.array([j for j,k in enumerate(d['labels'])if k.startswith(name)],int)
                if not len(idx):continue
                stem=f'{sector}_{name}'
                if method=='slow'and model=='shape':
                    dims,s=loc_grid(d,t,idx)
                    maps[f'{source}_{name}_{sector}']=s
                    acc[source,name].append(s)
                err={}
                for typ in ['short','long']:
                    b=(source,method,model)
                    m,V,E,y,rho=combine(d,idx,t,typ)
                    err[typ]=np.linalg.norm(E,axis=0)
                    # For all source tests keep the same realization of
                    # the temporal noise in the entire spatial model.
                    bank[b][stem+'_'+typ]=E.astype('f')
                bank[b][stem+'_value']=m
                bank[b][stem+'_cov']=V
                bank[b][stem+'_gain']=t.w
                bank[b][stem+'_pos']=t.pos
                bank[b][stem+'_ap']=t.ap@t.H
                bank[b][stem+'_gram']=t.cors
                for j,k in enumerate('ABCD'):
                    amp=np.linalg.norm(m[:,j])
                    ref=0. if len(idx)==1 else (.329 if name=='fast' else -.277 if name=='rot'else 0.)
                    phase=(np.arctan2(m[1,j],m[0,j])/(2.*np.pi)+ref+.5)%1.-.5 if len(idx)==2 else ''
                    single=m[:,j+4]/t.w[j]
                    out=dict(**meta,name=name,site=k,axes=len(idx),amplitude=amp,inphase=m[0,j],phase=phase,
                             single=single[0],score=y[:,j+4]@y[:,j+4],response=t.w[j],
                             short=err['short'][0,j],long=err['long'][0,j],height=t.ap@t.H[:,j]*m[0,j])
                    sectors.append(out)
    save(M/'sources.csv',info);save(M/'sectors.csv',sectors)
    for k,data in bank.items():
        np.savez_compressed(M/('amp_'+'_'.join(k)+'.npz'),**data)
    for (k,name),data in acc.items():
        H=sum(data);d=dims[np.argmax(H)]
        maps[f'{k}_{name}']=H
        print(k,name,len(data),*d,H.max(),flush=True)
    np.savez_compressed(M/'center_maps.npz',**maps,offset=dims)
if __name__=='__main__':compute()
