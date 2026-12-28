"""Wide companions. Only a sky acceleration perpendicular to proper motion.
This intentionally discards any acceleration parallel to the proper motion.
No absolute radial velocity or companion RV enters the fit or injections.
"""
from physics import *
import os
sys.path.insert(0,str(EPOCH.parent))
import census as c
def fit(o,mu,rng):
    # Fit the two sky curvature components. The coordinate of interest has
    # zero response to perspective acceleration in the tangent-plane limit.
    mu=mu/np.linalg.norm(mu)
    t=o['t']; xy=np.column_stack((o['E'],o['N']))/o['s'][:,None]
    A=xy@np.column_stack((mu,(-mu[1],mu[0])))*(t[:,None]**2/2.)
    base=c.basis(np.column_stack([o['q'],A[:,0]]))
    v=c.project(base,A[:,1]); W=v/(v@v)
    z=c.project(base,o['z']); acc=W@z
    assert abs(W@A[:,0])<1.e-9 and abs(W@A[:,1]-1)<1.e-9 and np.max(abs(W@o['q']))<1.e-10
    design=np.column_stack([o['q'],A]);d=np.linalg.lstsq(design,o['z'],rcond=None)[0]
    assert abs(d[-1]-acc)<1.e-9
    def null(n):
        x=z*W/np.sqrt(1.-np.sum(base*base,axis=1))
        coeff=np.bincount(o['ids'],weights=x)
        signs=rng.integers(0,2,(n,len(coeff)),dtype=np.int8)*2-1
        return signs@coeff
    sim=null(100000); noise=np.sort(null(100000))
    crit=np.quantile(abs(sim),.99)
    p=(1+sum(abs(sim)>=abs(acc)))/(len(sim)+1)
    def prob(shift):
        # Integrate over the second independent noise bank at each tested orbit.
        upper=len(noise)-np.searchsorted(noise,crit-shift,side='right')
        lower=np.searchsorted(noise,-crit-shift,side='left')
        return (lower+upper)/len(noise)
    return W,dict(visits=len(t),blocks=int(max(o['ids'])+1),years=np.ptp(t),alpha_perp=acc,
           bootstrap_sd=np.std(sim),threshold_abs_99=crit,nominal_p=p,
           validation_false_alarm=prob(0.)),prob
def response(o,W,M,d,a,mj,ci,e,w,phase,node):
    # Barycentric astrometric reflex, in mas. Units AU, yr, M_sun and pc.
    m=mj*JUP;P=np.sqrt(a**3/(M+m));alpha=1000*(a/d)*(m/(M+m))
    mean=2*np.pi*o['t'][:,None]/P+phase
    H=mean.copy()
    for j in range(9):H-=(H-e*np.sin(H)-mean)/(1-e*np.cos(H))
    assert np.max(abs(H-e*np.sin(H)-mean))<1.e-9
    xx=np.cos(H)-e;yy=np.sin(H)*np.sqrt(1.-e*e)
    X=xx*np.cos(w)-yy*np.sin(w);Y=ci*(xx*np.sin(w)+yy*np.cos(w))
    ra=X*np.cos(node)-Y*np.sin(node);dec=X*np.sin(node)+Y*np.cos(node)
    proj=(W*o['E']/o['s'])@ra+(W*o['N']/o['s'])@dec
    return alpha*proj,P,alpha
def main():
    T,N,S=readstars()
    old=os.getcwd();os.chdir(EPOCH.parent)
    data=c.epochs();os.chdir(old)
    stars=by(EPOCH/'gaia_hosts.csv')
    meta=[];cells=[]
    for j,h in enumerate(['GJ 436','GJ 3090']):
        r=stars[h];t=T[r['planet']]
        M=float(r['star_msun']);d=float(r['dist_pc'])
        mu=np.array([float(r['pmra']),float(r['pmdec'])])
        star0={'period_d':float(r['period_d'])};epochs=data[r['source_id']]
        o=c.system(star0,epochs)
        weights,b,prob=fit(o,mu,np.random.default_rng(202612281+10*j))
        meta.append(dict(host=h,method='reference',**b))
        print(h,b,flush=True)
        for i,(name,kw) in enumerate([('without_scan_harmonics',{'harm':False}),('unflagged_only',{'clean':True})]):
            o2=c.system(star0,epochs,**kw)
            _,stats,_=fit(o2,mu,np.random.default_rng(202612282+10*j+i))
            meta.append(dict(host=h,method=name,**stats))
        n=6144
        rng=np.random.default_rng(20261228+j)
        w,phase,node=rng.uniform(0,2*np.pi,(3,n))
        e0=rng.uniform(0,.7,n);ci=rng.uniform(-1,1,n)
        # Mutual-angle scenarios specify present geometry only.
        i1=np.radians(float(by(PARENT/'epoch_study/raw/nea.csv','pl_name')[r['planet']]['pl_orbincl']))
        cI=rng.uniform(-np.cos(np.deg2rad(80)),np.cos(np.deg2rad(80)),n)
        polar=np.cos(i1)*cI+np.sin(i1)*np.sqrt(1-cI*cI)*np.cos(rng.uniform(0,2*np.pi,n))
        for label,inc,e in [('isotropic',ci,e0),('isotropic_circular',ci,0.),('polar_band',polar,e0)]:
            trials=[('grid',a,m) for a in [5.4,6.8,10.,15.,20.,30.]for m in [.05,.16,.3,.55,1.,2.22,5.,10.]]
            if h=='GJ 436' and label=='isotropic_circular':
                for lnL in [1.24,1.59]:
                    trials+=[('JADE_lnL_'+str(lnL),a,a**3/np.exp(lnL)/317.828) for a in [5.4,6.8,10.,15.,20.]]
            for case,a,m in trials:
                shift,P,alpha=response(o,weights,M,d,a,m,inc,e,w,phase,node)
                pr=prob(shift)
                cells.append(dict(host=h,geometry=label,case=case,a_AU=a,mass_mj=m,period_yr=P,reflex_mas=alpha,
                         angular_a_arcsec=a/d,circular_acc_mas_yr2=4*np.pi**2*alpha/P**2,n=n,
                         median_abs_fitted_acc=np.median(abs(shift)),prob_flag=pr.mean(),
                         orientation_mcse=pr.std()/np.sqrt(n)))
                if case=='grid' and a in (6.8,10.,15.) and m==.55:print(h,label,a,m,P,alpha,pr.mean(),flush=True)
    save('wide_test.csv',meta);save('wide_grid.csv',cells)
if __name__=='__main__':main()
