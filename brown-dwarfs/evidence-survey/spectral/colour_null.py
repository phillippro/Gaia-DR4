"""A null experiment in which *any* common velocity curve cancels.

The Doppler displacement (including an exosatellite, perspective and the
outer orbit) is common to all wavelengths on each night. Use the covariance
across the two bands, including shared detector calibration. Measure a
*difference* only. No use of the published velocities, except the period of
the conditional diagnostic. Do not multiply results from alternate extractions.
"""
from segment_gls import *
from scipy.linalg import helmert,block_diag
from scipy.special import logsumexp
from numpy.polynomial.legendre import leggauss
def compress_pair(tag,divide=9,by='colour'):
    d,rows,H,v,R=inputs(tag)
    h=column(rows,'h').astype(int);x=column(rows,'index').astype(int)
    if by=='colour':g=h>=divide
    elif by=='det':g=h%3==divide
    elif by=='order':g=h//3==divide
    elif by=='wet':g=column(rows,'cal_se')>np.median(column(rows,'cal_se'))
    else:raise ValueError(by)
    # One estimate for each band and night, by a common linear compression.
    A=H*g[:,None];B=H*(~g[:,None]);ok=(np.minimum(A.sum(0),B.sum(0))>=2)
    if ok.sum()<12:return
    # Remove all rows on dates where either band would have fewer than two
    # segments. Otherwise their velocity constraint would affect the other dates.
    sel=(H@ok.astype(float))>0
    d=[r for i,r in enumerate(d) if ok[i]]
    A=A[sel][:,ok];B=B[sel][:,ok];H=H[sel][:,ok];v=v[sel];R=R[sel][:,sel]
    n=len(d)
    U=np.column_stack((A,B));D=np.column_stack((np.eye(n),-np.eye(n)))
    L=np.linalg.cholesky(R)
    W=solve_triangular(L,U,lower=True)
    V=np.linalg.inv(W.T@W);G=D@V@W.T
    y=G@solve_triangular(L,v,lower=True)
    C=D@V@D.T
    check=np.max(abs(G@solve_triangular(L,H,lower=True)))
    assert check<5e-8 and np.linalg.eigvalsh(C).min()>0
    assert np.max(np.abs(D@V@W.T@W-D))<1e-7
    return d,y,C,dict(n=n,plus=len(h[g]),minus=len(h[~g]),used=len(v),cancel=check)
def nuisance(d,law):
    t=column(d,'bjd')-2460230.
    a=[]
    if law in ('berv','extended'):
        x=column(d,'BERV')/10.
        a.extend([x*250.,x*x*160.])
    if law in ('season','extended'):
        a.extend([250.*(column(d,'season')==j) for j in (1,3)])
    if law=='extended':
        for k in ('water','airmass','wave_shift','width','snr'):
            a.append(130.*(column(d,k)-np.mean(column(d,k)))/np.std(column(d,k)))
    if law=='year':
        a.extend([180.*g(TAU*t*f/365.25) for f in (1,2) for g in [np.cos,np.sin]])
    return np.column_stack(a) if a else np.empty((len(t),0))
def score(d,y,C,law='base',p=171.11,prior=200.,n=72,check=False):
    t=column(d,'bjd')-2460230.
    H=helmert(len(d));B=nuisance(d,law)
    C0=H@(C+B@B.T)@H.T
    X=H@np.column_stack([np.cos(TAU*t/p),np.sin(TAU*t/p)])
    Y=H@y
    q,u=leggauss(n);s=np.exp(np.log(1.e3)*(1.+q)*.5)
    R=C0[None,:,:]+s[:,None,None]**2*np.eye(len(Y))
    W=np.linalg.inv(R);S=X.T@W@X
    T=np.linalg.inv(S+np.eye(2)/prior**2)
    b=X.T@W@Y
    m=(T@b[:,:,None])[:,:,0]
    L0=np.log(u*.5)-.5*(np.linalg.slogdet(R)[1]+Y@W@Y)
    L=L0+.5*((b*m).sum(axis=1)+np.linalg.slogdet(T)[1]-4.*np.log(prior))
    weight=np.exp(L-logsumexp(L))
    M=m.T@weight;A=(m.T*weight)@m+(T*weight[:,None,None]).sum(0)-np.outer(M,M)
    if check:
        K=R+prior*prior*X@X.T
        L2=np.log(u*.5)-.5*(np.linalg.slogdet(K)[1]+Y@np.linalg.inv(K)@Y)
        np.testing.assert_allclose(L,L2,rtol=1e-7,atol=1.e-7)
        H2=helmert(len(d))[::-1]
        assert np.linalg.norm(H2@np.ones(len(d)))<1.e-13
    # Direction agrees in sign with the maximum near t0 + 118 d.
    phi=TAU*118./p;unit=np.array([np.cos(phi),np.sin(phi)])
    def qs(k):return np.interp(.5,np.cumsum(np.exp(k-logsumexp(k)))-.5*np.exp(k-logsumexp(k)),s)
    return dict(p=p,prior=prior,law=law,mean_cos=M[0],mean_sin=M[1],var_cos=A[0,0],var_sin=A[1,1],cov=A[0,1],
                projected=unit@M,projected_sd=np.sqrt(unit@A@unit),ln_diff=logsumexp(L)-logsumexp(L0),
                s0=qs(L0),s1=qs(L),p_gain=2*(L[0]-L0[0])+4*np.log(prior)-np.linalg.slogdet(T[0])[1])
def main():
    out=[];ts=[];checks=[]
    for tag in ['segBT','seg90','segBT97','segBT17','segBT19','segBT78','segBTsoft','segBTcolour','segcolour','segsoft']:
        for by,div in [('colour',9)]+([('colour',6),('colour',12)]+[('det',i) for i in range(3)] if tag in ['seg90','segBT'] else []):
            c=compress_pair(tag,div,by)
            if c is None:continue
            d,y,C,r=c
            common=dict(data=tag,by=by,split=div,**r)
            if by=='colour' and div==9:
                for i,a in enumerate(d):
                    ts.append(dict(data=tag,date=a['date'],velocity=y[i],sd=np.sqrt(C[i,i]),**{'cov_%02d'%k:z for k,z in enumerate(C[i])}))
            for law in ['base','berv','season','year','extended']:
                q=score(d,y,C,law,check=True);z=score(d,y,C,law,n=144)
                checks.append(abs(z['ln_diff']-q['ln_diff']))
                out.append(dict(**common,**q))
                if law=='base' and div==9:
                    print(tag,len(d),*[round(q[k],2) for k in ('ln_diff','projected','projected_sd','s0','s1')],flush=True)
            for s in [100.,400.]:out.append(dict(**common,**score(d,y,C,prior=s)))
    print('max quadrature difference',max(checks))
    assert max(checks)<1.e-4
    save('../results/cd_colour.csv',out);save('bt_colour_nights.csv',ts)
if __name__=='__main__':main()
