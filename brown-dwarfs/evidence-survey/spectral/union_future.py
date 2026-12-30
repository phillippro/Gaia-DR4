"""Joint predictions conditional on exactly 24 observed nights.

Use only the differential velocity of the publication-only January and
February observations. Preserve atmospheric and calibration covariance
between those two measurements and each of the six withheld visits.
"""
import sys
from unique import *
from attach_sky import epochs,predict
import hashlib
def entries(v,rep,j,k,data,z,formal):
    tag='skyfit_%s_%s_grouped_%d_%d_0'%(v,k,j,rep)
    with np.load(F/(tag+'.npz')) as f:
        x=f['y'];w=f['w'];ln=float(f['logz']);cols=f['fields']
    terms=[]
    for m in range(0,len(w),768):
        u=dict(zip(cols,x[m:m+768].T))
        t,_,_=compute(v,k,j>=2,data,u,False,True)
        c=t['cov']
        variance=formal+c[:,0,0]+c[:,1,1]-2*c[:,0,1]
        terms.append(-.5*(np.log(2.*np.pi*variance)+(z-t['mean'][:,1])**2/variance))
    l=np.concatenate(terms)
    now=logsumexp(np.log(w)+l)
    check,=[r for r in read('unique_votes_%s_%d'%(v,rep)) if r['law']==k and int(r['model'])==j and
             r['case']=='continue' and r['region']=='any']
    assert abs(ln+now-float(check['ln_final']))<1e-8
    return tag,np.exp(np.log(w)+l-now),ln+now,l
def condition(a,y,formal,r0):
    # Input columns 0,1 are the occupied dates. The final 6 are still unmeasured.
    m=a['mean'];C=a['cov']
    err=formal+C[:,0,0]+C[:,1,1]-2*C[:,0,1]
    l=-.5*(np.log(2*np.pi*err)+(y-m[:,1])**2/err)
    assert np.max(abs(l-r0))<1e-7
    cross=C[:,2:,1]-C[:,2:,0]
    M=m[:,2:]+cross*((y-m[:,1])/err)[:,None]
    R=C[:,2:,2:]-cross[:,:,None]*cross[:,None,:]/err[:,None,None]
    R=.5*(R+R.transpose(0,2,1))
    assert np.linalg.eigvalsh(R).min()>0.
    # Independent density ratio evaluated in contrast coordinates.
    A=block_diag(np.array([[-1.,1.]]),helmert(6))
    trial=np.array([0.,y,-120.,20.,250.,-380.,40.,110.])
    V=A@(C+np.diag(np.r_[formal/2.,formal/2.,np.full(6,35.**2)]))@A.T
    W=A[1:,2:]@(R+np.eye(6)*35.**2)@A[1:,2:].T
    def density(V,x):
        q=np.einsum('ni,nij,nj->n',x,np.linalg.inv(V),x)
        return -.5*(q+np.linalg.slogdet(V)[1]+x.shape[1]*np.log(2.*np.pi))
    d=density(V,(trial-m)@A.T)-density(W,(trial[2:]-M)@A[1:,2:].T)-l
    assert max(abs(d))<1.e-6
    return dict(mean=M-M[:,0,None],cov=R,orbit=a['orbit'][:,2:]-a['orbit'][:,2,None],P=a['P'],K=a['K'],jitter=a['jitter']),max(abs(d))
def act(v,rep,size=2048):
    label=v.replace('seg','union')
    time,xy=epochs(v);t,b,x,C=field(v)
    d,dates,z,sig=testdata(v)
    d8=np.r_[d[0],t[-6:]],np.r_[d[1],b[-6:]],x,C
    assert np.all(np.diff(d8[0])>0.)
    rng=np.random.default_rng(991154+rep*16000+sum(map(ord,label)))
    rv={};pos={};checks=[];audit=[]
    for B in [0,1]:
        rows=[]
        for l,k in enumerate(names):
            for j in [2*B,2*B+1]:
                tag,p,ln,u=entries(v,rep,j,k,d,z,sig)
                rows.append((k,l,j,tag,p,ln,u))
        logs=np.array([a[-2] for a in rows]);Z=logsumexp(logs)
        weights=np.exp(logs-Z)
        counts=np.diff(np.r_[0,np.floor(weights.cumsum()*size+rng.random()).astype(int)])
        assert counts.sum()==size
        res=[];pack=[];suf=str(B)
        for (k,l,j,tag,w,ln,lnew),n,prior in zip(rows,counts,weights):
            if n==0:continue
            take=rng.choice(len(w),n,p=w/w.sum())
            with np.load(F/(tag+'.npz')) as f:
                par=dict(zip(f['fields'],f['y'][take].T))
                pars=f['x'][take]
            a,er,di=compute(v,k,B,d8,par,True)
            ans,delta=condition(a,z,sig,lnew[take])
            ans.update(law=np.full(n,l),model=np.full(n,j))
            sky,A,O,ep=predict(j,par,pars,d8[0][0],time,xy)
            pack.append(ans);res.append((sky,A,O))
            checks.append(dict(data=label,rep=rep,B=B,law=k,j=j,n=n,epoch_error=ep,rv_check=max(di,delta)))
            audit.append(dict(data=label,rep=rep,model=j,law=k,weight=prior,draws=n,lnZ=ln,
                     group_lnz=Z-np.log(len(rows)),corr_err=er,forecast_err=max(di,delta)))
        rv['z'+suf]=Z-np.log(len(rows))
        for fieldname,array in zip(['sky','star','moon'],zip(*res)):
            pos[fieldname+suf]=np.concatenate(array)
        for key in pack[0]:
            a=np.concatenate([r[key] for r in pack])
            if key=='cov':
                T=np.linalg.cholesky(a);ii,jj=np.tril_indices(6)
                rv['lower'+suf]=T[:,ii,jj].astype('f4')
            else:rv[key+suf]=a.astype('f4')
        print(v,rep,B,Z-np.log(len(rows)),max(r['rv_check'] for r in checks),flush=True)
    pre='continuation_future_%s_%d'%(label,rep)
    path=D/(pre+'.npz')
    np.savez_compressed(path,t=t[-6:],names=np.array(names),**rv)
    save(pre+'.csv',audit)
    stamp=hashlib.sha256(path.read_bytes()).hexdigest()
    q='sky_future_%s_%d'%(label,rep)
    np.savez_compressed(D/(q+'.npz'),t=time[2:],source=stamp,**pos)
    save(q+'.csv',[dict(r,source=stamp) for r in checks])
if __name__=='__main__':
    v=sys.argv[1].split(',');i=int(sys.argv[2]);act(v[i%len(v)],i//len(v))
