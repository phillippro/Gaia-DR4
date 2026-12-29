"""Temperature limit from the minimum light-travel time, independent of angle.

Band data in mJy on the WISE Vega system. For an optically thin grain the
emission law is Q_abs times B. A grey grain is the Q_abs = 1 limit.
The same thermal cap is used for short-delay and compact fluxes ONLY in
the grey two-component experiment. No equality of the two origins is assumed.
"""
from thermal import *
from scipy.linalg import block_diag

@lru_cache(None)
def locus(mat='grey',a=.1):
    T=np.arange(150.,3001.,2.)
    bands=[]
    for key in ('W1','W2'):
        w,q=filter_response(DA,key)
        absq=np.ones_like(w) if mat=='grey' else np.exp(cross(mat,a)(np.log(w)))
        bands.append(bb(w,T)@(q*absq))
    color=bands[0]/bands[1]
    assert np.all(np.diff(color)>0.)
    return PchipInterpolator(T,color,extrapolate=False)

@lru_cache(None)
def lumQ(mat,a,T):
    return meanQ(mat,a,T)
@lru_cache(None)
def hottest(r16,D,fac=1.,mat='grey',a=.1,source=10000.):
    T4=PEAK*fac*(D/D0)**2/(16*np.pi*SIG*(r16*R0)**2)
    if mat=='grey':return T4**.25
    # Grain receives bolometric luminosity with a blackbody spectral shape.
    target=T4*lumQ(mat,a,source)
    return brentq(lambda T:T**4*lumQ(mat,a,T)-target,50.,8000.)

def colors(t,d,D,cap,fac=1.,mat='grey',a=.1,source=10000.):
    assert t>d
    r=c*100*DAY*(t-d)/2/R0
    tl=min(cap,hottest(r,D,fac,mat,a,source))
    assert tl>=150.
    f=locus(mat,a)
    # h for any hot grain. k for grains with a delay > t-d.
    h=float(f(cap));k=float(f(tl))
    return r,tl,h,k

def solve(a1,b1,b2,k,h):
    # At b, F1=S1+L1+C1. L1 <= k*L2 and S1+C1 <= h*(S2+C2).
    # Since S1<=a1, get F1 <= k*b2 + (1-k/h)*(a1+C1).
    u=1-k/h
    ceiling=np.minimum(h*b2,k*b2+u*a1)
    gap=(b1-k*b2-u*a1)
    low=np.nan if u<1e-10 else np.maximum(0.,gap/(b1*u))
    return ceiling,gap,low

def cases():
    (a,ya,_),(b,yb,_)=pub(DA)[1:3]
    rows=[]
    for D in (34.8,40.,50.7,53.2,66.4):
        for d in [90.,120.,150.,180.,210.,240.,270.,300.,320.]:
            for cap in [1500.,1800.,2000.]:
                for fac in [.5,1.,1.5,2.,4.]:
                    for mat in (['grey','Gra','Sil'] if d==150 and D in [34.8,53.2] and fac==1. else ['grey']):
                        for s in ([.1] if mat=='grey' else [.01,.1,1.]):
                            for star in ([10000.] if mat=='grey' else [6000.,10000.,15000.]):
                                r,tl,h,k=colors(a,d,D,cap,fac,mat,s,star)
                                maxf,gap,lo=solve(ya[0],yb[0],yb[1],k,h)
                                mx=unit(DA,cap)[0]*(D0/D*radius(b,2300.)/R0)**2/yb[0]
                                req=lo if mat=='grey' else np.nan
                                rows.append(dict(D=D,d=d,cap=cap,peak_multiple=fac,mat=mat,size=s,star=star,
                                       Rmin16=r,Tlong=tl,h=h,k=k,min_long=1.-ya[0]/yb[0],
                                       max_echo_W1=maxf,delta_W1=yb[0]-maxf,
                                       grey_compact_lower=req,grey_compact_upper=min(1.,mx) if mat=='grey' else np.nan,
                                       grey_passes=(yb[0]<=h*yb[1] and gap<=(1-k/h)*mx*yb[0]) if mat=='grey' else None))
    f=save(rows,'echo_colour')
    print(f.query('D==53.2 and d==150 and cap==1800 and star==10000 and peak_multiple==1').round(4).to_string(index=False))
    print(f.query('D==53.2 and d==150 and mat=="grey" and cap==1800').round(4).to_string(index=False))
    # LP verification of the relaxed bound. Redder W2-only residual allowed.
    for z in f.query('D==53.2 and d==150 and star==10000 and peak_multiple==1').itertuples():
        result=linprog([-1.,-1.],A_ub=[[1.,0.],[1./z.h,1./z.k]],b_ub=[ya[0],yb[1]],method='highs')
        assert result.success and np.isclose(-result.fun,z.max_echo_W1)
    # Simulations check necessity, including admixture of arbitrary cool W2.
    rng=np.random.default_rng(808302)
    n=100000
    h=rng.uniform(.7,2.,n);k=h*rng.uniform(.1,.99,n)
    S2,L2,C2,U2=rng.random((4,n))
    S1=h*S2*rng.random(n);C1=h*C2*rng.random(n);L1=k*L2*rng.random(n)
    a1=S1+rng.random(n);b2=S2+L2+C2+U2
    gap=(S1+L1+C1)-k*b2-(1-k/h)*a1
    assert np.all(gap<=(1.-k/h)*C1+1e-10)
    # Force equality of the inequalities for the allowed bounding spectra.
    S1=h*S2;C1=h*C2;L1=k*L2
    np.testing.assert_allclose((S1+L1+C1)-k*(S2+L2+C2)-(1-k/h)*S1,(1-k/h)*C1,atol=2e-14)

def covariance(q,floor):
    u=q[[v for v in q.columns if v.startswith('err_')]].fillna(0.).values
    C=u@u.T
    np.testing.assert_allclose(np.sqrt(C.diagonal()),q.e,rtol=1.e-6)
    return C+np.diag(np.maximum(0.,q.ctrlMAD.values**2-C.diagonal())+(q.f.to_numpy()*SCALE*floor)**2)

def phot(n,band,floor,lo=0.,hi=5000.):
    v=read('forced_visits')
    q=v[(v.name==n)&(v.band==band)&v.phase.between(lo,hi)].sort_values('phase')
    o=read('ir_dates')
    o=o[(o.name==n)&o.matched&(o.band==band)]
    if n==HCC:o=o[o.phase<800.]
    assert len(o)==(6 if n==DA else 5)
    scale=o.ratio.median()
    return q,q.f.values*scale,covariance(q,floor)*scale**2

def obs(floor,table,cal):
    if table=='published':
        t,x,e=zip(*pub(DA));t=np.array(t)
        y=np.array(x).T
        C=np.diag((SCALE*y*np.hypot(np.array(e).T,floor)).ravel()**2)
        # For the published subset use the tabulated effective dates.
        first=t;last=t
    else:
        v1,x1,c1=phot(DA,'W1',floor)
        v2,x2,c2=phot(DA,'W2',floor)
        assert np.array_equal(v1.visit.values,v2.visit.values)
        times=read('image_log').query('name==@DA and quality=="ok" and band==1').groupby('visit').mjd.agg(['min','max'])
        first,last=[phase(times.loc[v1.visit,k].values,DA) for k in ['min','max']]
        y=np.stack([x1,x2]);t=v1.phase.values
        C=block_diag(c1,c2)
    C+=block_diag(*[np.outer(z,z)*(SCALE*cal)**2 for z in y])
    return t,first,last,y,C

def family():
    """Centred Gaussian maximum, conditional on plug-in covariance and fixed physics.
    Includes all eligible date pairs. It does not cover model/onset selection.
    """
    rows=[];errs=[];details=[]
    N=100000
    for table in ('published','forced'):
        for floor,cal in [(0.,0.),(.03,0.),(.05,0.),(.05,.05),(.1,.05),(.1,.1)]:
            t,first,last,y,C=obs(floor,table,cal)
            d=150.
            assert first.min()>d
            n=len(t)
            i,j=np.triu_indices(n,1)
            eye=np.eye(2*n)
            M=(last[j]-d)/(first[i]-d)
            h,k=np.array([colors(a,d,D0,1800.)[2:] for a in first]).T
            ii=np.flatnonzero((i==1)&(j==2)).item()
            assert abs(t[i[ii]]-351)<1 and abs(t[j[ii]]-518)<1.
            for mode in ['time','colour']:
                if mode=='time':
                    if table!='forced' or cal>0:continue
                    A=eye[j]-M[:,None]*eye[i]
                else:
                    A=eye[j]-(1.-k[i]/h[i])[:,None]*eye[i]-k[i,None]*eye[n+j]
                y0=y.ravel()
                U=A@np.linalg.cholesky(C)
                s=np.linalg.norm(U,axis=1)
                z=A@y0/s;U/=s[:,None]
                rng=np.random.default_rng(528518)
                draws=np.concatenate([(rng.standard_normal((4000,n*2))@U.T).max(axis=1) for _ in range(N//4000)])
                prob=lambda u: (1+np.sum(draws>=u))/(N+1)
                im=np.argmax(z)
                rec=dict(table=table,mode=mode,floor=floor,common=cal,N=N,pairs=len(i),d=d,
                         a=t[1],b=t[2],contrast=(A@y0)[ii],sigma=s[ii],z_pair=z[ii],
                         pair_against_max=prob(z[ii]),a_max=t[i[im]],b_max=t[j[im]],zmax=z[im],exceed=prob(z[im]),
                         crit95=np.quantile(draws,.95))
                rows.append(rec)
                if table=='forced' and mode=='time':
                    ref=read('test_family').query('name==@DA and band=="W1" and d==150 and floor==@floor').iloc[0]
                    assert np.isclose(z.max(),ref.zmax,atol=1e-6)
                    assert abs(rec['exceed']-ref.curve_p)<.008
                if mode=='colour':
                    # Partition limits conditional on the selected pair and calibration model.
                    # Cal errors shift the observed vector, disk cap held in physical units.
                    samples=y0[:,None]+np.linalg.cholesky(C)@rng.normal(size=(len(y0),N))
                    t0,t1,t2=samples[[1,2,n+2]]
                    assert np.all(t1>0.)
                    _,_,lo=solve(t0,t1,t2,k[1],h[1])
                    upper=np.minimum(1.,unit(DA,1800.)[0]*(radius(t[2],2300.)/R0)**2/t1)
                    o={key:rec[key] for key in ('table','floor','common','N')}
                    for q,u in [('lower',lo),('upper',upper)]:
                        for p,val in zip([5,16,50,84,95],np.percentile(u,[5,16,50,84,95])):o[f'{q}{p}']=val
                    o.update(zero=np.mean(lo==0.),violates=np.mean((lo>upper)|(t1>h[1]*t2)))
                    errs.append(o)
                    # Calibration and date subsets are kept visible for independent checks.
                    if floor==cal==.05:
                        for l,(a,b) in enumerate(zip(i,j)):
                            details.append(dict(table=table,a=t[a],b=t[b],first=first[a],h=h[a],k=k[a],
                                  f1a=y[0,a],f1b=y[0,b],f2b=y[1,b],contrast=(A@y0)[l],sigma=s[l],z=z[l]))
    save(errs,'echo_colour_errors');save(details,'echo_colour_pairs')
    print(save(rows,'selection').round(5).to_string(index=False))
    v=read('forced_variants')
    for name in SN:
        w=v[(v.name==name)&(v.band=='W1')]
        r=read('clock').query('name==@name and source=="forced" and band=="W1"').iloc[0]
        assert len(w)==60 and np.allclose(w.late/w.early,w.ratio)
        assert np.allclose([w.ratio.min(),w.ratio.max()],[r.minR,r.maxR])
def main():cases();family()
if __name__=='__main__':main()
