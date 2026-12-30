"""HD 4113 C. Condition on the known high-eccentricity HD 4113 Ab planet.

Fit Ab once with all observed velocities and absolute and relative positions.
No external orbital measurement is entered as a second likelihood. Report
odds for an additional C orbit, and compare a second planet around A.
The named-planet prior is deliberately conditional and common to all fits.
"""
from draws import *
import sample,sys
from condition import design
K='4113'
def published_start(m):
    row=next(csv.DictReader(open(D/'inputs'/'reference_4113.csv')))
    P,K0,e,T,w,i,O=json.loads(row['parameters'])[9:]
    # Old code stores the orbit of A. The new code adds the opposite
    # displacement to C-A and subtracts it from both absolute A channels.
    x=inner(float(row['star_uas'])/1000.,i,O,((m.ref-T)*2.*np.pi/P)%(2.*np.pi),P,'A',m.w0,e,(w+np.pi)%(2.*np.pi))
    v=np.r_[m.w0,x];l,a=m.score(v,'A',m.old)
    old=sum(a[14:17])+a[22];err=old-float(row['total'])
    assert abs(err)<2.e-4,(old,err,a[14:17],a[22])
    assert abs(a[9]-float(row['mass']))<1.e-7
    return v,row,a
def chart_for(m):
    start,_,_=published_start(m)
    step=m.predict(start,'A')[0]-m.predict(m.w0)[0]
    data=m.y.copy()
    try:
        # During proposal construction only, initialize the wide state after
        # removing the fitted eccentric orbit. Keep original imaging residuals
        # inside the conditional image update, which evaluates the new orbit.
        m.y=data-step
        x,L,W,Q,c,ok=design(m)
        assert ok
        m.y[m.icol]=data[m.icol]
        return sample.proposal(m,x,L,W,Q)
    finally:m.y=data
class Planet(sample.Posterior):
    def __init__(self,m,h,scale=1.,preset='base',chart=None):
        assert h[0]=='A'
        if chart is None:chart=chart_for(m)
        super().__init__(m,h,scale,preset,chart)
        self.zero[0]=np.log(524.);self.span[0]=np.log(530./524.)
        self.zero[1]=np.log(.8);self.span[1]=np.log(3.5/.8)
        self.zero[2]=.78;self.span[2]=.97-.78
    def adjust(self,u):
        v=u.copy();idx=self.n
        y=.8*np.exp(self.span[1]*v[...,idx+1])
        # Log-uniform projected mass, followed by an isotropic orientation
        # truncated only at a true stellar planet mass of 13 MJ.
        ci=(2.*v[...,idx+3]-1.)*np.sqrt(1.-(y/13.)**2)
        v[...,idx+1]-=.5*np.log1p(-ci**2)/self.span[1]
        v[...,idx+3]=.5*(ci+1.)
        return v
    def maps(self,U):return super().maps(self.adjust(U))
    def __call__(self,u):return super().__call__(self.adjust(u))
def component(m,x,h,noise,delta):
    y=m.predict(x,h)[0]
    # Actual residual with the additional stellar 526-d motion transferred
    # intact to the imaged companion. The same sky displacement is present
    # in C-A under each assignment. Refit frame and instrument velocities.
    W,_=m.whiten(noise)
    a=W@(y-m.y);b=W@(y-m.y-delta)
    shift=b*b-a*a
    return shift[m.icol].sum(),shift[m.acol].sum(),shift[m.rcol].sum()
def check():
    m=Model(K)
    v,row,a=published_start(m)
    y=m.predict(v,'A')[0]-m.predict(m.w0)[0];u=y.copy();u[m.icol]=0.
    image,absolute,rv=component(m,v,'A',m.old,u)
    rows=[]
    assert abs(image)<1.e-7 and abs(absolute+rv-24782.351989)<.01,(image,absolute,rv)
    chart=chart_for(m);rng=np.random.default_rng(4421881)
    for j in (1,3,4):
        h=HOSTS[j]
        z=Planet(m,h,chart=chart);err=z.verify()
        A=z.maps(rng.random((1000,z.dim)))
        ps=np.exp(A[:,m.nw]);mm=np.exp(A[:,m.nw+1]);y0=mm*np.sqrt(1.-A[:,m.nw+3]**2)
        assert min(ps)>524. and max(ps)<530. and max(mm)<=13. and min(y0)>=.8 and max(y0)<=3.5
        rows.append(dict(model=j,jac=err,old=sum(a[14:17])+a[22],image=image,absolute=absolute,rv=rv))
        print(rows[-1],flush=True)
    write('planet4113_checks',rows)
def fit(idx):
    rep,t=divmod(idx,3)
    sample.Posterior=Planet
    sample.run(K,[1,3,4][t],887640+idx,[720,815,1120,1400][rep],['rwalk','rslice','rwalk','rslice'][rep],
               [1.,.95,1.08,1.04][rep],'base',None,'planet4113',.055,85+rep*6)
def summary():
    m=Model(K);rows=[];extra=[];trans=[]
    rng=np.random.default_rng(637711)
    for j in [1,3,4]:
        h=HOSTS[j];X,M,w,z,Z,E=load(K,j,['planet4113'],3)
        q=dict(hd=K,j=j,logz=z,spread=np.ptp(Z),se=np.linalg.norm(E)/len(E),ess=ess(w),
               delta=z-rows[0]['logz'] if rows else 0.)
        q.update({'rep%d'%k:v for k,v in enumerate(Z)})
        for key,y in [('a',M[:,0]),('e',M[:,1]),('MA',M[:,4]),('MC',M[:,5]),('plx',M[:,7])]:
            for tag,v in zip(('16','50','84'),quant(y,w,[.16,.5,.84])):q[key+tag]=v
        rows.append(q)
        for ix,host in enumerate(h):
            a=orbit_values(X,M,h,9,ix)
            a['msini']=a['m']*np.sin(np.deg2rad(a['i']))
            r=dict(hd=K,j=j,component=ix,host=('C' if host=='B' else host))
            for key in ['p','m','K','alpha','i','e','msini']:
                for tag,v in zip(('025','16','50','84','975'),quant(a[key],w,[.025,.16,.50,.84,.975])):
                    r[key+tag]=v
            extra.append(r)
        if j==1:
            for idx in resamp(w,192,rng):
                x=X[idx];signal=m.predict(x[:16],'A')[0]-m.predict(x[:9])[0]
                signal[m.icol]=0.
                im,al,rv=component(m,x[:16],'A',x[16:],signal)
                trans.append(dict(idx=idx,image=im,astrometry=al,rv=rv,total=im+al+rv))
    write('planet4113_summary',rows);write('planet4113_orbits',extra);write('planet4113_transfers',trans)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    elif sys.argv[1]=='summary':summary()
    else:fit(int(sys.argv[1]))
