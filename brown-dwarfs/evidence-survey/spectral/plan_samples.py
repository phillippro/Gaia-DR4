"""Design new 2027 observations of CD−35 2722 B. No 2026 validation fluxes or positions.
This module does not overwrite the archive predictions. The group membership
and time-correlated conditional model are the same as the 24-night calculation.
"""
from union_future import *
from pathlib import Path
from scipy.linalg import helmert,block_diag
STORE=F.parent/'campaign'
TAGS=['rawseg90','rawsegBT','rawsegSpline']
CLASSES=['none','B','peak','alias']
def filename(tag,r,large=False):return STORE/(('more_' if large else 'all_')+'%s_%d.npz'%(tag,r))
def future(d):
    rows=read('design_dates');t=column(rows,'bjd')
    assert np.all(np.diff(t)>10.) and t[0]>max(d[0])
    return t,(np.r_[d[0],t],np.r_[d[1],column(rows,'berv')],d[2],d[3])
def condition_plan(a,y,formal,r0):
    m=a['mean'];C=a['cov'];q=m.shape[1]-2
    err=formal+C[:,0,0]+C[:,1,1]-2*C[:,0,1]
    l=-.5*(np.log(2*np.pi*err)+(y-m[:,1])**2/err)
    assert max(abs(l-r0))<1.e-7
    cross=C[:,2:,1]-C[:,2:,0]
    M=m[:,2:]+cross*((y-m[:,1])/err)[:,None]
    R=C[:,2:,2:]-cross[:,:,None]*cross[:,None,:]/err[:,None,None]
    R=.5*(R+R.transpose(0,2,1))
    # Verify the conditional using distinct contrast projections, per realization.
    A=block_diag([[-1.,1.]],helmert(q))
    trial=np.r_[0.,y,np.resize([-68.,181.,286.,-310.,60.],q)]
    V=A@(C+np.diag(np.r_[formal/2.,formal/2.,np.full(q,53.**2)]))@A.T
    W=A[1:,2:]@(R+np.eye(q)*53.**2)@A[1:,2:].T
    def density(V,x):
        r=np.einsum('ni,nij,nj->n',x,np.linalg.inv(V),x)
        return -.5*(r+np.linalg.slogdet(V)[1]+x.shape[1]*np.log(2.*np.pi))
    e=max(abs(density(V,(trial-m)@A.T)-density(W,(trial[2:]-M)@A[1:,2:].T)-l))
    assert e<1.e-6 and np.linalg.eigvalsh(R).min()>-1.e-6
    # Store the means relative to the first future epoch. Preserve the full covariance.
    L=np.linalg.cholesky(R+np.eye(q)*1.e-7);ii,jj=np.tril_indices(q)
    return dict(rv=M-M[:,:1],tril=L[:,ii,jj],orbit=a['orbit'][:,2:]-a['orbit'][:,2,None],
           P=a['P'],K=a['K'],jitter=a['jitter']),max(e,max(abs(l-r0)))
def draw(tag,r,n=4096):
    large=n>4096
    STORE.mkdir(exist_ok=True,parents=True)
    d,_,y,var=testdata(tag);t,data=future(d)
    time,xy=epochs(tag);time=np.r_[time[:2],t]
    rng=np.random.default_rng(170611+977*r+sum(map(ord,tag))+100000*large)
    src=[];records=[];out=dict(t=t)
    for k,law in enumerate(names):
        for j in range(4):
            key,w,ln,l=entries(tag,r,j,law,d,y,var)
            with np.load(F/(key+'.npz')) as f:
                P=f['y'][:,list(f['fields']).index('Pb')] if j>=2 else None
            src.append((k,law,j,key,w,ln,l,P))
    for prefix in CLASSES:
        parts=[];nodes=[]
        for k,law,j,key,w,ln,l,P in src:
            if (prefix=='none')!=(j<2):continue
            if prefix=='peak':w=w*((P>150.)&(P<200.))
            if prefix=='alias':w=w*((P>104.)&(P<123.))
            total=w.sum()
            if total<1.e-40:continue
            nodes.append((k,law,j,key,w/total,l,ln+np.log(total)))
        logs=np.array([p[-1] for p in nodes]);L=logsumexp(logs)
        wt=np.exp(logs-L)
        counts=np.diff(np.r_[0,np.floor(wt.cumsum()*n+rng.random()).astype(int)])
        assert counts.sum()==n
        for (k,law,j,key,w,l,ln),weight,count in zip(nodes,wt,counts):
            if not count:continue
            ix=np.searchsorted(np.cumsum(w),(np.arange(count)+rng.random(count))/count)
            with np.load(F/(key+'.npz')) as f:
                cols=f['fields'];a=f['y'][ix];b=f['x'][ix]
            maxerr=0.
            for start in range(0,count,320):
                sl=slice(start,start+320)
                par=dict(zip(cols,a[sl].T))
                q,e,g=compute(tag,law,j>=2,data,par)
                post,delta=condition_plan(q,y,var,l[ix[sl]])
                sky,A,B,ep=predict(j,par,b[sl],data[0][0],time,xy)
                post.update(sky=sky-sky[:,:1],A=A-A[:,:1],B=B-B[:,:1],
                           law=np.full(len(ix[sl]),k),model=np.full(len(ix[sl]),j))
                parts.append(post)
                maxerr=max(e,g,delta,ep,maxerr)
            records.append(dict(tag=tag,rep=r,hypothesis=prefix,law=law,m=j,n=count,weight=weight,
                       ess=1./(w@w),wmax=max(w),group_L=L-np.log(14.),source_L=ln,error=maxerr))
        print(tag,r,prefix,L-np.log(14.),max(row['error'] for row in records),flush=True)
        out['z_'+prefix]=L-np.log(14.)
        for key in parts[0]:
            arr=np.concatenate([u[key] for u in parts])
            assert len(arr)==n
            if key in ('rv','sky','orbit','A','B','tril'):assert np.isfinite(arr).all()
            out[key+'_'+prefix]=arr.astype('f4') if key not in ('law','model') else arr.astype('i1')
    np.savez_compressed(filename(tag,r,large),**out)
    save(('design_more_' if large else 'design_audit_')+'%s_%d.csv'%(tag,r),records)
if __name__=='__main__':
    k=int(sys.argv[1]);draw(TAGS[k%3],k//3,int(sys.argv[2]) if len(sys.argv)>2 else 4096)

