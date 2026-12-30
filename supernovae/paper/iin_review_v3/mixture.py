"""Two-epoch necessary conditions for an echo plus compact thermal component."""
from thermal import *
def excess(a,b,d,rise):
    return np.maximum(0.,1-(b-d)/(a-d)/rise)
def limits(a,b,d,ya,yb,capa,capb):
    M=(b-d)/(a-d)
    low=excess(a,b,d,yb/ya)
    high=min(1.,capb/yb)
    # Constrain the compact fraction at a as well, using the brightest possible b.
    initial=min(1.,capa/ya,1.-(yb/ya)/M*(1-high))
    return M,low,high,initial
def tests():
    # Random causal histories, arbitrary emission before d, nonincreasing after d.
    rng=np.random.default_rng(201518)
    runs=[]
    for a,b,d in [(351,518,150),(255,415,150),(352,519,209),(121,310,120)]:
        M=(b-d)/(a-d)
        # Widths and integration use left-open, right-closed intervals.
        w=np.r_[1,a-d,a-d+1,b-d,b+1,rng.integers(1,b*2,4095)]
        light=np.empty((len(w),b))
        light[:,:d]=rng.lognormal(size=(len(w),d))
        light[:,d:]=np.sort(rng.lognormal(size=(len(w),b-d)),axis=1)[:,::-1]
        sums=np.c_[np.zeros(len(w)),light.cumsum(1)]
        def out(q):
            return (sums[:,q]-sums[np.arange(len(w)),np.maximum(0,q-w)])/w
        x=out(a);y=out(b)
        assert (y<=M*x+1e-10).all()
        weight=rng.lognormal(size=len(w))
        assert weight@y <= M*(weight@x)
        # Constant output from d onward on a shell wide enough to attain equality.
        width=b-d
        assert abs(min(width,b-d)/min(width,a-d)-M)<1e-14
        # Delay concentrated away from zero can violate the bound.
        lag=a-d+15
        assert a-lag<d and b-lag>=d
        ca,cb=rng.random((2,len(w)))
        assert np.all(excess(a,b,d,(y+cb)/(x+ca))<=cb/(y+cb)+1e-9)
        runs.append(dict(a=a,b=b,d=d,n=len(w),M=M,peak_ratio=(y/x).max(),
                       mixture_ratio=(weight@y)/(weight@x),equality_width=width,pass_bound=True))
    save(runs,'echo_tests')
def run():
    tests()
    ((a,ya,ea),(b,yb,eb))=pub(DA)[1:3]
    rows=[];errors=[];witness=[];dynamics=[]
    for d in [90.,120.,150.,180.,200.,210.,220.,240.]:
        for D in (34.8,53.2):
            for vel in (2100.,2300.,2500.):
                for cap in [1200.,1400.,1500.,1600.,1800.,2000.]:
                    for idx in (0,1):
                        y1,y2=ya[idx],yb[idx]
                        u=unit(DA,cap)[idx]
                        v1,v2=[u*(radius(t,vel)/R0*D0/D)**2 for t in (a,b)]
                        M,lo,hi,initial=limits(a,b,d,y1,y2,v1,v2)
                        need=brentq(lambda t:unit(DA,t)[idx]*(radius(b,vel)/R0*D0/D)**2-lo*y2,50.,4000.) if lo>0 else 0.
                        rows.append(dict(band='W'+str(idx+1),a=a,b=b,d=d,D=D,v=vel,Tmax=cap,M=M,F1=y1,F2=y2,
                             minimum=lo,maximum=hi,fa_max=initial,possible=hi>=lo,Tneeded=need,
                             vneeded=vel*np.sqrt(lo*y2/v2),Dmax=D*np.sqrt(v2/(lo*y2)) if lo>0 else np.nan))
    # Conditional example, same compact temperature and area for W1 and W2.
    # Test only the necessary shell inequalities. No gray assumption for the extended light.
    for D in (34.8,53.2):
        for value in [.17,.25,.35,.5]:
            for T in [1500.,1800.]:
                cap=unit(DA,T)*(radius(b,2300)/R0*D0/D)**2
                fill=value*yb[0]/cap[0]
                compact=cap*fill
                remaining=yb-compact
                M=(b-150.)/(a-150.)
                ok=(fill<=1 and np.all(remaining>=0) and np.all(remaining<=ya*M))
                witness.append(dict(D=D,T=T,fill=fill,share1=value,share2=compact[1]/yb[1],
                                  echo1=remaining[0]/ya[0],echo2=remaining[1]/ya[1],passes=ok))
    rng=np.random.default_rng(6122015)
    for floor in [0.,.03,.05,.10]:
        xa,xb=[y[0]*np.exp(rng.normal(size=100000)*np.hypot(e[0],floor)*SCALE) for y,e in [(ya,ea),(yb,eb)]]
        for d in [120.,150.,180.,210.]:
            low=excess(a,b,d,xb/xa)
            high=unit(DA,1800.)[0]*(radius(b,2300.)/R0)**2/xb
            r=dict(floor=floor,d=d,p_zero=np.mean(low==0.),p_incompatible=np.mean(high<low))
            for key,m in [('low',low),('high',high)]:
                for q in [5,16,50,84,95]:r[key+str(q)]=np.percentile(m,q)
            errors.append(r)
    for n in SN:
        for band in ['W1','W2']:
            for row in read('clock').query('name==@n and band==@band').itertuples():
                tmin=row.a-(row.b-row.a)/(row.R-1.)
                a,b=row.a,row.b
                r=row.R
                for d in range(0,int(a)):
                    m=(b-d)/(a-d)
                    # If local emission falls after d, any contribution with
                    # lag <= a-d can only fade from a to b. Longer delays require r >= c(a-d)/2.
                    dynamics.append(dict(name=n,band=band,source=row.source,d=d,M=m,rise=r,
                          required=excess(a,b,d,r),dmin=tmin,ratio=r/m,delayed_min=1-1./r,
                          delay_minday=a-d,Rmin16=c*100*(a-d)*DAY/2/R0))
    q=save(rows,'mixed_bounds')
    print(q.query('band=="W1" and v==2300 and d==150 and Tmax in [1500,1800]').round(4).to_string(index=False))
    g=save(errors,'mixed_errors')
    print(g.query('d==150').round(3).to_string(index=False))
    print(save(witness,'mixtures').query('share1==0.25').round(3))
    save(dynamics,'echo_limits')
if __name__=='__main__':run()
