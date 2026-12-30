"""How much of each distortion could the other template measure?

Project out an arbitrary common translation, on top of the calibration
priors. Compute the Fisher information transfer, separate and shared
components of the profile scores, and the conditional likelihoods on
well-matched segments as well as on the full sample.
"""
from common_pixels import *
from scipy.stats import ncx2
def compare(label,blocks,key):
    T,Q,P,b,R=combine_segments(blocks);u=len(Q)
    t=bg.col([bg.read(D/'epochs.csv')[i] for i in T],'bjd')
    seq=[]
    cols={'shape':[1,2],'external':[4,5],'odd':[2],'BTodd':[5]}
    for a,d in [('shape','external'),('external','shape'),('odd','BTodd'),('BTodd','odd')]:
        ix=[0]+cols[a]+cols[d]
        J=np.r_[tuple(np.arange(u)+i*u for i in ix)]
        M=P[np.ix_(J,J)];e=b[J]
        F=M[u:,:u]@inverse(M[:u,:u])
        S=symmetric(M[u:,u:]-F@M[:u,u:]);r=e[u:]-F@e[:u]
        k=len(S)//2
        A,B,C=S[:k,:k],S[k:,k:],S[k:,:k]
        # Gaussian least-squares projection of source onto the destination.
        v=inverse(A)@r[:k];vpost=inverse(A+np.eye(k)/.75**2)@r[:k]
        w=inverse(B)@r[k:]
        fitted=inverse(B)@C@v
        sig=float(v@A@v);seen=float(w@B@w)
        total=float(r@inverse(S)@r)
        e1=vpost@A@vpost;e2=vpost@C.T@inverse(B)@C@vpost
        canonical=np.linalg.svd(np.linalg.solve(np.linalg.cholesky(B),C)@np.linalg.inv(np.linalg.cholesky(A).T),compute_uv=False)
        assert 0<=e2<=e1+1.e-5 and canonical.max()<1.000001
        # A conditional residual of the destination after optimally using
        # every source coefficient accounts for the common measurement noise.
        H0=C@inverse(A);Z=symmetric(B-H0@C.T);res=r[k:]-H0@r[:k]
        zz=float(res@inverse(Z)@res)
        assert abs(zz-(total-sig))<1.e-5
        seq.append(dict(case=label,temperature=key,source=a,dest=d,segments=len(blocks),n=len(T),df=k,
            minangle=canonical.min(),median_overlap=np.median(canonical),max_overlap=canonical.max(),
            observed=sig,destination=seen,total=total,increment=zz,p_increment=chi2.sf(zz,k),
            predicted_src=e1,predicted_dst=e2,shared_fraction=e2/e1,
            noiseless_projection=float(fitted@B@fitted/sig),rms_gain=np.linalg.norm(fitted)/np.linalg.norm(v),
            rms_signal=np.std(Q.T@v[-u:]),rms_other=np.std(Q.T@w[-u:])))
    if label!='matched':return seq
    for name,idx in [('ref',[0,1,2]),('theory',[0,4,5]),('dual',[0,1,2,4,5]),('rigid',[0])]:
        ids=np.r_[tuple(np.arange(u)+i*u for i in idx)]
        Z=P[np.ix_(ids,ids)];x=b[ids];S=Z.copy()
        S[u:,u:]+=np.eye(len(S)-u)/.75**2
        V=inverse(S);y=V@x
        U,d=schur(S,x,min(len(x),3*u))
        np.testing.assert_allclose(inverse(U)@d,y[:3*u],atol=1.e-7)
        # The static spectrum and all shift calibration columns have
        # already been refitted on this reduced set of segments.
        np.savez_compressed(H/f'fit_cmmatched{name}.npz',T=T,Q=Q,v=y[:3*u],C=V[:3*u,:3*u],time=t,
             vel=y[:u]@Q*1.e3,cov=(Q.T@V[:u,:u]@Q)*1.e6,cols=idx[1:3],M=U,b=d,sd=.75)
    return seq
def main():
    sel=[r for r in bg.read(H/'pixel_segments.csv') if r['method']=='bt18']
    ok=[int(r['h']) for r in sel if float(r['corr'])>=.65 and abs(float(r['shift']))<3.]
    print('matched',ok,flush=True)
    out=[]
    for k in plan:
        data=[]
        for h in eligible():
            with np.load(OUT/f'{k}_{h:02d}.npz') as z:data.append((h,dict(z)))
        out+=compare('all',data,k)
        if k=='bt18':
            out+=compare('matched',[(h,z) for h,z in data if h in ok],k)
            out+=compare('remaining',[(h,z) for h,z in data if h not in ok],k)
    bg.save(H/'pixel_visibility.csv',out)
    for t in out:
        if t['temperature']=='bt18':
            print(t['case'],t['source'],*[round(t[k],4) for k in ('observed','destination','increment','median_overlap','shared_fraction')])
if __name__=='__main__':main()
