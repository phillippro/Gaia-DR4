"""Exploratory activity and stellar-velocity diagnostics for HD 4747.
Window maxima and synchronized within-block sign flips are conditional on
the adopted wide-orbit trend and noise. These are not search evidences.
"""
from activity4747 import *
from scipy.special import logsumexp
def scan(t,y,ii,W,label,rng,draws=2048,slopes=False):
    t=t-np.mean(t);n=len(t);span=np.ptp(t)
    step=1./(9.*span)
    test=[18.88256,27.7,1/(1/18.88256+1/365.25),1/(1/18.88256-1/365.25)]
    freq=np.r_[np.arange(.001,.1+.01*step,step),1./np.array(test)]
    periods=1./freq
    # Fitted baseline removed again on each artificial realization.
    O=[];blocks=[]
    for k in np.unique(ii):
        u=ii==k;O.append(u)
        if slopes:O.append((t-np.mean(t[u]))*u)
        last=-np.inf
        for j in np.flatnonzero(u)[np.argsort(t[u])]:
            if t[j]-last>6.:blocks.append([])
            blocks[-1].append(j);last=t[j]
    O=np.array(O,dtype=float).T
    Q,R=np.linalg.qr(W@O)
    assert np.min(abs(np.diag(R)))>1.e-9
    A=W-Q@(Q.T@W)
    r=y-O@np.linalg.solve(R,Q.T@(W@y))
    # x is already projected. Generic blocks resample the correlated noise
    # only approximately. TESS uses two-day contiguous blocks within each visit.
    if slopes:
        bins=np.floor(t/2.).astype(int)
        blocks=[np.flatnonzero(bins==j) for j in np.unique(bins)]
    block=np.full(n,-1,int)
    for j,ids in enumerate(blocks):block[ids]=j
    assert block.min()>=0
    sign=rng.choice([-1.,1.],(len(blocks),draws))[block]
    X=A@np.column_stack((r,sign*r[:,None]))
    X/=np.maximum(np.linalg.norm(X,axis=0,keepdims=True),1.e-14)
    X=np.ascontiguousarray(X,dtype=np.float32)
    best=np.zeros(X.shape[1]);data=[];special=[]
    for q in range(0,len(freq),512):
        phi=2.*np.pi*freq[q:q+512,None]*t
        rows=np.stack([np.cos(phi),np.sin(phi)],axis=1)@A.T
        H=np.linalg.cholesky(rows@rows.swapaxes(1,2))
        Z=(np.linalg.inv(H)@rows).reshape(-1,n)
        assert np.allclose((Z**2).sum(1),1.)
        d=(np.asarray(Z,np.float32)@X)**2
        gain=d[::2]+d[1::2]
        best=np.maximum(gain.max(0),best)
        data.extend(gain[:,0].tolist())
        if q+len(gain)>len(freq)-len(test):
            special.extend(gain[max(0,len(freq)-len(test)-q):].copy())
    data=np.array(data);idx=np.argmax(data)
    info=dict(series=label,n=n,n_independent_offsets=len(set(ii)),block_count=len(blocks),span=span,n_frequency=len(freq),
        n_sign_draws=draws,max_P=periods[idx],max_fraction=data[idx],max_p_cond=(1+sum(best[1:]>=best[0]))/(draws+1))
    for lag,s in zip(['1888','277','alias_plus','alias_minus'],special):
        info.update({lag+'_fraction':s[0],lag+'_local':(1+sum(s[1:]>=s[0]))/(draws+1),
            lag+'_global':(1+sum(best[1:]>=s[0]))/(draws+1)})
    return info
def series(n=2048):
    rng=np.random.default_rng(77509)
    d=prepare('season');m=Model(K,data=d)
    t,ii,idx,g=observed(d);cov,offset=basecov(m,g);r=[]
    X,M,w,*_=load(K,0,['scale20'],2)
    X=X[resamp(w,1536,rng)]
    pred=np.vstack([predict(m,X[q:q+256],'',t)[1][:,:,2] for q in range(0,len(X),256)])
    C=cov(np.median(X[:,m.nw:],axis=0))
    rr=d['yr'][g]-np.median(pred,axis=0)
    slopes=idx
    ins=d['ins'][ii]
    E=dat('TESS4747')
    for k in list(idx)+['ground','Keck','Coralie','TESS','TESS_slope']:
        if k in idx:
            y=idx[k];ok=np.isfinite(y)
            for p in set(ii):
                if np.sum((ii==p)&ok)<6:ok[ii==p]=False
            a=scan(t[ok],y[ok],ii[ok],np.eye(ok.sum()),k,rng,n)
        elif k.startswith('TESS'):
            u=np.array([float(z['mjd']) for z in E]);v=np.array([float(z['pdcsap']) for z in E]);b=np.array([int(z['block']) for z in E])
            for j in np.unique(b):
                ok=b==j;q=v[ok]/np.median(v[ok])-1.
                s=1.4826*np.median(abs(q))
                v[ok]=np.clip(q,-6.*s,6.*s)/s
            a=scan(u,v,b,np.eye(len(v)),k,rng,n,k.endswith('slope'))
        else:
            ok=np.ones(len(t),bool) if k=='ground' else np.char.startswith(ins,'K' if k=='Keck' else 'C')
            a=scan(t[ok],rr[ok],ii[ok],chol(C[np.ix_(ok,ok)]),k,rng,n)
        print(k,a['max_P'],a['max_p_cond'],a['1888_global'],flush=True);r.append(a)
    write('activity_scan',r)
    out=[]
    for i in range(len(t)):
        out.append(dict(inst=ins[i],t=t[i],observed=d['yr'][g][i],wide=np.median(pred[:,i]),
            residual=rr[i]-np.mean(rr[ii==ii[i]]),unc=np.sqrt(C[i,i]),**{k:y[i] for k,y in idx.items()}))
    write('activity_residuals',out)
if __name__=='__main__':series(*map(int,sys.argv[1:]))
