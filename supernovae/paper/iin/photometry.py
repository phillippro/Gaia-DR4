"""Matched-phase tests; run from this directory."""
from common import *
import itertools
from scipy.optimize import brentq

T=np.array([245.,430.,610.])
def ratio(v):
    a,b,c=v
    return (b-c)/(a-c)
def law(t,tau):
    return np.exp(-(t-t[0])/tau)
def visits(n,band='G'):
    if band=='G':
        g=phot[phot.target_name==n]
        d=pd.DataFrame(dict(t=g.t,f=g.g_flux,e=g.g_flux_error))
    else:
        q=ground(n)
        q=q[q.band==band]
        assert set(q.system)=={'AB'}
        v=10**(-.4*(q.mag-20))
        d=pd.DataFrame(dict(t=q.t,f=v,e=v*q.mag_err*np.log(10)/2.5))
    d=d.dropna().sort_values('t')
    out=[]
    for _,r in d.groupby((d.t.diff()>1.).cumsum()):
        s=np.std(r.f)/np.sqrt(len(r)-1) if len(r)>1 else 0.
        out.append((r.t.mean(),r.f.mean(),max(s,np.linalg.norm(r.e)/len(r)),len(r)))
    return pd.DataFrame(out,columns=['t','f','e','N'])
def weights(t,x,skip=None):
    ind=np.arange(len(t))
    if skip is not None:ind=ind[ind!=skip]
    b=np.searchsorted(t[ind],x)
    assert (b>0).all() and (b<len(ind)).all()
    left,right=ind[b-1],ind[b]
    a=(x-t[left])/(t[right]-t[left])
    W=np.eye(len(t))
    return W[left]*(1-a[:,None])+W[right]*a[:,None]
def analyze(n,band,gen):
    d=visits(n,band)
    t,f,e=d.t.values,d.f.values,d.e.values
    W=weights(t,T)
    idx=np.nonzero(W.sum(0))[0]
    means=W@f
    er=np.linalg.norm(W*e,axis=1)
    r=ratio(means)
    y=[]
    for i,j in zip(*W.nonzero()):
        y.append(dict(name=n,band=band,day=T[i],phase=t[j],f=f[j],e=e[j],weight=W[i,j],N=d.N.iloc[j]))
    res=dict(name=n,band=band,ratio=r,remaining=means[2]/means[0],mag_interp=ratio(np.exp(W@np.log(f))),
             F1=means[0],F2=means[1],F3=means[2],e1=er[0],e2=er[1],e3=er[2])
    for floor in (0,.03,.10):
        sigma=np.hypot(e,f*floor*np.log(10)/2.5)
        wc=W[:,idx]
        m=means[:,None]+(wc*sigma[idx])@gen.normal(size=(len(idx),40000))
        a,b=np.percentile(ratio(m),[16,84])
        res[f'low{floor}'],res[f'high{floor}']=a,b
    if band=='G':
        def q(tau):return ratio(W@law(t,tau))
        # Match cadence by sampling each benchmark on the same visits.
        res['Co']=q(111.3)
        res['tau']=brentq(lambda u:q(u)-r,20,2000)
        res['wind_lo'],res['wind_hi']=sorted(ratio(W@(t**(-s))) for s in (1/3,3/5))
        res['power']=brentq(lambda s:ratio(W@(t**(-s)))-r,.01,10)
        for key,values in [('leave',[ratio(weights(t,T,j)@f) for j in idx]),
                          ('monotone',[ratio(x) for x in itertools.product(*[f[a>0] for a in W])])]:
            res[key+'_min'],res[key+'_max']=min(values),max(values)
    return res,y
def main():
    gen=np.random.default_rng(42101)
    out=[];which=[];grid=[]
    for n in SNe:
        for b in 'Ggri':
            a,y=analyze(n,b,gen)
            out.append(a);which+=y
        d=visits(n)
        for x in itertools.product(range(245,281,5),range(430,471,5),range(580,651,5)):
            grid.append([*x,n,ratio(weights(d.t.values,np.array(x))@d.f.values)])
    grid=pd.DataFrame(grid,columns=['early','middle','late','name','ratio'])
    grid=grid.pivot(index=['early','middle','late'],columns='name',values='ratio')
    grid['difference']=grid.SN2015da-grid.SN2017hcc
    grid.to_csv('results/phases.csv')
    print('Grid',grid.min().values,grid.max().values)
    res=pd.DataFrame(out)
    res.to_csv('results/shape.csv',index=False)
    pd.DataFrame(which).to_csv('results/anchors.csv',index=False)
    print(res.drop(columns=['F1','F2','F3','e1','e2','e3']).round(4).to_string(index=False))
    # Same-epoch colour, matched by common MJD without interpolation.
    points=[]
    for n in SNe:
        g=ground(n)
        g=g[g.band.isin(['g','r','i'])]
        w=g.pivot_table(index=['mjd','t','instrument'],columns='band',values=['mag','mag_err']).dropna()
        for (mjd,t,inst),row in w.iterrows():
            m,e=row['mag'],row['mag_err']
            points.append(dict(name=n,mjd=mjd,t=t,instrument=inst,C=.5*(m.g+m.i)-m.r,
                              e=np.sqrt(.25*(e.g**2+e.i**2)+e.r**2)))
    col=pd.DataFrame(points)
    col.to_csv('results/colours.csv',index=False)
    for n in SNe:
        for a,b in [(420,480),(550,630),(680,800)]:
            v=col[(col.name==n)&col.t.between(a,b)]
            print(n,a,len(v),v[['t','C','e']].median().round(3).to_list())
if __name__=='__main__':main()
