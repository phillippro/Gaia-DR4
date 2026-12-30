"""Independent exposure quadrature on every retained event template.

Split the integration interval at all four possible contacts. Evaluate
the Kepler orbit at Gauss-Legendre nodes without timing-grid interpolation.
The discovery scores are descriptive. Test the apocentre approximation
with the actual drifting period as well as the reference period.
"""
from dip_shapes import *
from numpy.polynomial.legendre import leggauss
from functools import lru_cache
@lru_cache(None)
def nodes(n):return leggauss(n)
def analytic(t,e,p,a,b):
    m=t*(2.*np.pi/p)
    # Halley's method on the eccentric anomaly since apocentre.
    u=m.copy()
    for _ in range(6):
        r=u+e*np.sin(u)-m;d=1.+e*np.cos(u);u-=2.*r*d/(2.*d*d+e*np.sin(u)*r)
    assert max(abs((u+e*np.sin(u)-m).ravel()))<1.e-11
    return np.sqrt(a*a*(1.-e*e)*np.sin(u)**2+(b*(e+np.cos(u))/(1.+e))**2)
def fraction(u,k):
    # Use the lens form with the Heron product for the triangle.
    w=np.zeros_like(u);w[u<=1.-k]=k*k
    ok=(u>1.-k)&(u<1.+k);x=u[ok]
    arg=np.maximum(0.,(1.+k-x)*(x+1.-k)*(x-1.+k)*(x+1.+k))
    c1=np.arctan2(np.sqrt(arg),1.-k*k+x*x)
    c2=np.arctan2(np.sqrt(arg),k*k-1.+x*x)
    w[ok]=(c1+k*k*c2-.5*np.sqrt(arg))/np.pi
    assert w.min()>-1.e-9 and w.max()<k*k+1.e-9
    return w
def gettimes(e,p,a,b,k):
    def contact(t):
        return 0. if t<=b else brentq(lambda u:analytic(np.array([u]),e,p,a,b)[0]-t,0.,.6)
    return contact(1.+k),contact(1.-k)
def explicit(t,dt,e,p,a,b,k,n):
    h,l=gettimes(e,p,a,b,k)
    low=t-.5*dt;hi=t+.5*dt
    w=np.maximum(0.,np.minimum(hi,l)-np.maximum(low,-l))*k*k
    x,g=nodes(n)
    for start,end in [(-h,-l),(l,h)]:
        sel=(low<end)&(hi>start)
        if not any(sel):continue
        u=np.maximum(low[sel],start);v=np.minimum(hi[sel],end)
        y=(v-u)*.5
        tt=y[:,None]*x+(u+v)[:,None]*.5
        w[sel]+=y*(fraction(analytic(tt,e,p,a,b),k)@g)
    return w/dt,h,l
def validate(r,recs):
    T=lambda k:float(r[k])
    idx={'all':[v.n for v in recs if v.n!=114],
         'early':[v.n for v in recs if v.s<70],
         'late':[v.n for v in recs if v.s>=70 and v.n!=114],
         'no76':[v.n for v in recs if v.s!=76 and v.n!=114],
         'no14':[v.n for v in recs if v.n not in (14,114)],
         'partial':[v.n for v in recs]}[r['subset']]
    dt=np.concatenate([v.dt for v in recs]);y0=T('first_h');y1=T('last_h')
    t=np.concatenate([v.t-(y0+(y1-y0)*v.n/116.)/24. for v in recs])
    e=T('e');a=T('axis');b=T('b');k=T('radius')
    # Use the exact period in the final sensitivity check.
    p=T('period')
    y,h,l=explicit(t,dt,e,P,a,b,k,48)
    z,h0,l0=explicit(t,dt,e,P,a,b,k,18)
    v1,h1,l1=explicit(t,dt,e,p,a*(p/P)**(2./3.),b,k,48)
    length=max(abs(48.*h-T('t14')),abs(48.*l-T('t23')))
    result=dict(**r,width_err=3600.*length,quad_err=max(abs(y-z)))
    assert result['quad_err']<1.e-6 and result['width_err']<14.,result
    power=[];q0=0;check=0.;worst=0.
    for v in recs:
        s=slice(q0,q0+len(v.t));q0+=len(v.t)
        A=np.column_stack([y[s],z[s],v1[s]])*T('flux')/v.sigma
        A-=v.Q@(v.Q.T@A)
        score=2.*(A.T@v.Y)-np.sum(A*A,axis=0)
        # Refit the nuisance by direct least squares on the same residual.
        f=v.Y-A[:,0]
        loss=f-v.Q@np.linalg.lstsq(v.Q,f,rcond=None)[0]
        check=max(check,abs(float(score[0])-(v.Y@v.Y-loss@loss)))
        result['exact'+str(v.n)]=score[0]
        worst=max(worst,abs(score[0]-T('gain'+str(v.n))))
        if v.n in idx:power.append(score)
    assert q0==len(dt)and len(power)==int(r['cycles'])
    base,coarse,change=np.sum(power,axis=0)
    assert check<1.e-5 and abs(base-coarse)<.0001
    result.update(refit_err=check,exact=base,period_exact=change,quad_power=coarse-base,
                  interp=base-T('gain'),speed=change-base,max_phase=worst)
    for name in ['early','late']:
        result['exact_'+name]=sum(result['exact'+str(v.n)]for v in recs if (v.s<70)==(name=='early')and v.n!=114)
    return result
def main(tag,job):
    src='archMain'if job<21 else 'archFine'
    j=job if job<21 else job-21
    data=rd(W0/src/f'fit_{j}.csv')
    key=data[0];kind=key['source']
    records=[q for s in (15,22,75,76)for q in build(s,kind,key['model'],key['site'],key['slope'])]
    rows=[validate(r,records)for r in data]
    root=W0/tag;root.mkdir(exist_ok=True,parents=True)
    save(root/f'check_{job}.csv',rows)
    print(job,src,j,len(rows),*[max(abs(r[k])for r in rows)for k in ['interp','speed','width_err','quad_power','max_phase']])
if __name__=='__main__':main(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
