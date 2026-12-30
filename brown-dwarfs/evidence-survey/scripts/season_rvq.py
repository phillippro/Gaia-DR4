"""Independent global stellar integral for alternative HD 13724 noise models.

A partitioned fit is used to propose orbits and nowhere in the definition
of the stellar prior. All sky data and all activity covariance terms are
retained in the evaluated model. No multiplication of overlapping fits.
"""
import season137 as sc
import rv_cubature as rq
import numpy as np,sys
def model(key,which,rep):
    assert key=='hd13724' and which in ('clean','both','bothfix20','bothdrop1')
    s=which+'+all'
    return sc.build(sc.make(s,rep)),s
def ref(m,s,r,j):
    if j in (0,2):
        p,a=sc.source(s,'n' if j==0 else 'b',r)
        with np.load(p) as f:
            return f['x'],f['meta'],sc.probability(f['lw']),a
    # Proposal histogram only. Include both published and alias windows.
    names=['c','d']
    if 'fix' in s or 'drop' in s:names.append('g')
    hist=[];weights=[]
    for name in names:
        p,a=sc.source(s,name+('b' if j==3 else ''),r)
        with np.load(p) as f:
            hist.append(f['x']);weights.append(sc.probability(f['lw'])/len(names))
    return np.vstack(hist),None,np.concatenate(weights),None
if __name__=='__main__':
    rq.loadmodel=model
    rq.reference=ref
    _,which,tag,order,guide,tau,nr,nj=sys.argv
    rq.main('hd13724.'+which,tag,int(order),guide,float(tau),int(nr),int(nj),n_sources=2)
