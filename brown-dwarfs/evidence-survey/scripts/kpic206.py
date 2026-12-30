"""Resolution-limited sensitivity test for the two Sappey et al. plot markers.
The study gives a combined absolute value and plots two relative measurements.
Never add the combined result to the two points. Different treatments of their
velocity zero point are alternatives. Use the posterior at the observation dates.
"""
from archival import *
import sys
def base(k,i):
    if i<5:return ['main','slice','third'],i,'reference'
    if i<12:return ['robust%02d'%(i-5)],min(i-5,2) if i>9 else i-5,'outlier'
    return ['scale%02d'%(i-12)],[0,1,2,3,4,2,2,3][i-12],'seasonal'
def solve(i):
    rows=table('kpic_marks.csv')
    v=lambda name:np.array([float(r[name]) for r in rows])
    t=v('mjd_approx');y=v('v_rel_mps')
    err2=v('sigma')**2+25.**2
    k='206893';m=Model(k);folders,j,scheme=base(k,i);h=HOSTS[j]
    X,M,w,z,Z,*_=load(k,j,folders,minruns=2)
    p=X[:,m.nw+7*h.index('B')] if 'B' in h else None
    V=[];offset=[];variance=[]
    for u in range(0,len(X),512):
        x=X[u:u+512]
        R,A,B=predict(m,x,h,np.r_[t,t-.25,t+.25,60929.06,60544.19,60545.19])
        o,var=gaia_anchor(m,x,h)
        V.extend(np.stack([R[...,2],A[...,2],B[...,2]],axis=1))
        offset.extend(o);variance.extend(var)
    v=np.asarray(V);o=np.array(offset);var=np.array(variance)
    if i<5:kind='base'
    elif scheme=='outlier':kind={10:'fixed277',11:'P500'}.get(i,'base')
    else:kind={17:'fixed277',18:'P500',19:'P500'}.get(i,'base')
    tag=dict(hd=k,scheme=scheme,kind=kind,model=j,z=z,n=len(X),runs=len(Z))
    pred=[]
    for q,ti in enumerate(np.r_[t,t-.25,t+.25,60929.06,60544.19,60545.19]):
        r=dict(tag,t=ti)
        for u,a in [('rel',v[:,0,q]),('A',v[:,1,q]+o),('B',v[:,2,q]+o)]:
            for lab,val in zip(['16','50','84'],quant(a,w,[.16,.5,.84])):r[u+lab]=val
        r.update(anchor_error=quant(np.sqrt(var),w,.5),gaia_zero=quant(o,w,.5));pred.append(r)
    out=[];g=np.log(w)
    def stats(name,lp,mu,error,kdt=0):
        post=probability(g+lp)
        a=logsumexp(g+lp)
        d=dict(tag,test=name,dt=kdt,logpred=a,updated=z+a,ess=ess(post),largest=post.max(),
            observed=y[1]-y[0],sigma_diff=error)
        for lab,val in zip(['16','50','84'],quant(mu,w,[.16,.5,.84])):d['diff'+lab]=val
        if p is not None:
            d.update(p500=w@((np.exp(p)>470)&(np.exp(p)<540)),p500_after=post@((np.exp(p)>470)&(np.exp(p)<540)),
                     near277=w@(abs(np.exp(p)/277.59-1)<.05),near277_after=post@(abs(np.exp(p)/277.59-1)<.05))
        out.append(d)
    def gaussian(r,s2):return -.5*(r*r/s2+np.log(2*np.pi*s2))
    def pair(r,s2,c2):
        a=s2[0]+c2;b=s2[1]+c2
        det=s2.prod()+s2.sum()*c2
        return -.5*((r[:,0]**2*b+r[:,1]**2*a-2*r[:,0]*r[:,1]*c2)/det+np.log(det)+2*np.log(2*np.pi))
    for ix,dt in [(0,0.),(2,-.25),(4,.25)]:
        for name,a in [('B',v[:,2,ix:ix+2]),('relative',v[:,0,ix:ix+2])]:
            r=a-y
            mu=a[:,1]-a[:,0]
            for sb in [0.,590.]:
                # If the stellar error was included in both reported bars, remove
                # its common contribution before differencing. Bracket both cases.
                s=err2-sb**2
                stats(name+'_free_'+str(int(sb)),gaussian(r[:,1]-r[:,0],s.sum()),mu,np.sqrt(s.sum()),dt)
                if ix!=0:continue
                for noise in (0.,500.,1500.):
                    if name=='relative':
                        lp=pair(r,s,noise**2+sb**2)
                    else:
                        # Figure velocities treated as referred to Soubiran's
                        # -12.45 km/s stellar zero point, transformed back to a
                        # B velocity before applying the Gaia reference.
                        lp=pair(r+o[:,None]+12450.,s,noise**2+var)
                    stats(name+'_anchor_'+str(int(sb))+'_'+str(int(noise)),lp,mu,np.sqrt(s.sum()))
    a=v[:,2,:2]+o[:,None]
    for label,y0,sig in [('full',-9100.,790.),('chem',-10400.,500.)]:
        for weight in [.25,.50,.75]:
            u=weight*a[:,0]+(1.-weight)*a[:,1]
            for add in (0.,1000.):
                stats('combined_%s_%.2f_%d'%(label,weight,add),gaussian(u-y0,var+sig**2+add**2),a[:,1]-a[:,0],np.nan)
    write('sappey_%02d'%i,out);write('kpred_%02d'%i,pred)
if __name__=='__main__':solve(int(sys.argv[1]))

