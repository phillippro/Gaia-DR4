"""Evaluate binary timing and finite-exposure effects without new observations.
Use full-precision RV pairs, published closure phases and posterior samples.
The same nuisance draws are used on both sides of every likelihood ratio.
"""
from proposal import *
from phase_checks import Extra,exact
from numpy.polynomial.legendre import leggauss
def windows(rv,c=3):
    a=read(D/'clock_exposures.csv')
    p,w=leggauss(c)
    ids=np.repeat([int(row['i']) for row in a],c)
    mid=np.array([float(r['BJDmid_minus2400000p5']) for r in a])
    length=np.array([float(r['seconds']) for r in a])
    grid=(mid[:,None]+length[:,None]*p/(2.*86400.)).ravel()
    W=(ids[None,:]==np.arange(len(rv))[:,None])*np.tile(w,len(a))
    W/=W.sum(1)[:,None]
    assert np.allclose(W@grid,rv,rtol=0,atol=1.e-9)
    return grid,W
def audit(variant,rep=0,n=4096):
    assert not SET
    exact()
    rng=np.random.default_rng(18661+rep)
    p=Extra(variant)
    x,w,z=source(variant)
    ix=np.searchsorted(np.cumsum(w/w.sum()),(np.arange(n)+rng.uniform())/n)
    xx=x[ix]
    c=read(D/'clock_rv.csv')
    cp=read(D/'clock_cp.csv')
    mid,brv=([float(r[key]) for r in c] for key in ('UTC_mean_mid','bary'))
    bcp=np.array([float(r['bary']) for r in cp])
    assert np.max(abs(p.t-[float(r['mid']) for r in cp]))<1.e-9
    grid,L=windows(brv)
    y=np.empty((n,5));shift=np.empty((n,7,4))
    for i,t in enumerate(xx):
        r=orbit(t,p.allt)
        a,b=p.components(t,r[:p.nt],r[p.nt:,2])
        v=r[p.nt:,2]
        y[i,0]=-.5*a.sum()+b
        if i<10:np.testing.assert_allclose(y[i,0],p.function(t),atol=1.e-7)
        rv=orbit(t,np.r_[mid,brv,grid])[:,2]
        cm=orbit(t,bcp)
        h=rv[:7];g=rv[7:14];l=L@rv[14:]
        d,j=p.components(t,cm,g)
        y[i,1]=-.5*a.sum()+rv_ll(h,t[7],t[10],0.,p.shared)
        y[i,2]=-.5*d.sum()+j
        y[i,3]=-.5*d.sum()+rv_ll(l,t[7],t[10],0.,p.shared)
        y[i,4]=-.5*d.sum()+rv_ll(v,t[7],t[10],0.,p.shared)
        shift[i]=np.column_stack((h-v,g-v,l-g,l-v))
    results=[];V=y-y[:,:1]
    for case,ln in zip(['archive','utc_mid','bary_mid','bary_avg','bary_cp_only'],V.T):
        prob=np.exp(ln-logsumexp(ln))
        info=dict(model=variant,clock=case,rep=rep,n=n,ess=1./(prob@prob),highest=prob.max(),dlnZ=logsumexp(ln)-np.log(n))
        for j,name in enumerate(p.names):
            if j>10:continue
            for suffix,vv in zip(('16','50','84'),quant(xx[:,j],prob)):info[name+suffix]=vv
        results.append(info)
    rows=[]
    for i in range(7):
        item=dict(model=variant,rep=rep,i=i,mjd=tr[i],eBa=rv_e[i,0],eBb=rv_e[i,1])
        for j,label in enumerate(['utc_mid','bary_mid','smear','total']):
            for k,vv in zip(('16','50','84'),np.percentile(shift[:,i,j],[16,50,84])):item[label+k]=vv
        rows.append(item)
    write('chronology_'+variant+'_'+str(rep),results);write('velshift_'+variant+'_'+str(rep),rows)
    print(variant,[(a['clock'],round(a['dlnZ'],2),round(a['M50'],3),round(a['ess'])) for a in results],flush=True)
if __name__=='__main__':audit(['precision','night','night_shared','fiber'][int(sys.argv[1])%4],int(sys.argv[1])//4)
