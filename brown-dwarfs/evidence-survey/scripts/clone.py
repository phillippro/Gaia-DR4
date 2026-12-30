"""Conditional counterfactual. Which star-hosted companion would reproduce B-A?
Refit the linear frame and RV offsets. Keep the nonlinear orbit and noise exactly
as in each B posterior draw. The result is NOT a comparison of integrated models.
"""
from draws import *
import sys
def summarize(k,j,folders,label='all',cut=False):
    m=Model(k);n=m.nw
    X,M,w,*_=load(k,j,folders)
    h=HOSTS[j]
    assert h in ('B','AB')
    side=h.index('B')
    a=orbit_values(X,M,h,n,side)
    if cut:
        w*=((a['p']>=470)&(a['p']<=540))
    w/=w.sum()
    rng=np.random.default_rng(int(k)*51+j)
    take=resamp(w,8192,rng)
    X=X[take].copy();M=M[take]
    A=X.copy();idx=n+7*side+1
    mass=np.exp(A[:,idx])*np.cbrt((M[:,4]*MJ)**2*M[:,5])
    A[:,idx]=np.log(mass)
    kA=h.replace('B','A')
    base,metrics=m.batch(X,h);clone,am=m.batch(A,kA)
    assert np.max(abs(base+1.e100))>1.e95 and np.all(base>-1.e60) and np.all(clone>-1.e60)
    error=abs(metrics[:,14:17]-M[:,14:17]).max()
    assert error<1.e-6
    assert np.max(abs(am[:,8+3*side+2]-M[:,8+3*side+2]))<1.e-7
    test=(am[:,14:17]-M[:,14:17])
    np.testing.assert_allclose(2.*(base-clone),test.sum(1),atol=1.e-7)
    dxy=0.;same=0.
    for x,y in zip(X[:12],A[:12]):
        q=n+7*len(h)
        a0=m.predict(x[:q],h)[0];a1=m.predict(y[:q],kA)[0]
        dxy=max(dxy,abs((a0-a1)[m.icol][np.repeat(m.d['bb'],2)]).max())
    assert dxy<1.e-7
    out=[];p=orbit_values(X,M,h,n,side)
    for key,ok in [('all',mass>0),('stellar_prior',(mass>=.03)&(mass<=13.))]:
        if ok.sum()<32:continue
        row=dict(hd=k,model=j,branch=label,cut=key,n=ok.sum(),before=len(ok),fraction=ok.mean(),
             absolute_error=dxy,anchor_ess=ess(w),cheaper=np.mean(test[ok].sum(1)<0.))
        for l,z in [('period',p['p']),('moon_Mj',p['m']),('star_Mj',mass),('alpha_uas',p['alpha']),
                ('K_m_s',p['K']),('image_cost',test[:,0]),('scan_cost',test[:,1]),('rv_cost',test[:,2]),('total_cost',test.sum(1))]:
            for q,v in zip(['05','16','50','84','95'],np.percentile(z[ok],[5,16,50,84,95])):row[l+q]=v
        out.append(row)
    return out
def run(i):
    k=IDS[i];rows=[]
    folders=['main','slice','third']
    for j in (2,3):
        rows+=summarize(k,j,folders)
        if k=='206893':
            rows+=summarize(k,j,['period%02d'%b for b in [7]],'470_540')
            rows+=summarize(k,j,['fixed'],'fixed277')
    write('clone_'+k,rows)
    print(k,[(r['model'],r['branch'],round(r['star_Mj50'],2),round(r['total_cost50'],2)) for r in rows if r['cut']=='all'])
if __name__=='__main__':run(int(sys.argv[1]))
