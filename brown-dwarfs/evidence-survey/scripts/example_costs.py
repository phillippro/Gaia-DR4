"""Reconstruct the observed likelihood contributions of fixed trajectories.
Reduced inputs and saved predictions suffice. No compiled project library.
"""
from host_summary import H,R,read,table
import math,sys
import numpy as np
from scipy.linalg import solve_triangular
def least(y,Z,X,C,k):
    L=np.linalg.cholesky(C[np.ix_(k,k)])
    r=solve_triangular(L,(y-Z)[:,k].T,lower=True)
    h=solve_triangular(L,X[k],lower=True)
    s=np.linalg.norm(h,axis=0)
    z=h[:,s>1.e-12]/s[s>1.e-12]
    if z.shape[1]:
        b=np.linalg.lstsq(z,r,rcond=2.e-9)[0]
        r=r-z@b
    return np.sum(r*r,axis=0)
def build(write=False):
    with np.load(H/'direct_data.npz')as f:
        y,p,x,C,k,ids,b=[f[q] for q in ['y','pred','H','C','keep','ids','buckets']]
    assert np.all(k)
    pairs=[('images','B-A','c-A'),('absolute','GaiaAL','Hip'),('velocity','RV_Gaia','RV_HARPS')]
    groups=[np.isin(b,[l,r])for _,l,r in pairs]+[b=='mass']
    assert (np.sum(groups,axis=0)==1).all()
    for i,a in enumerate(groups):
        for d in groups[:i]:
            assert np.max(abs(C[np.ix_(a,d)]))<1.e-15
            assert not np.any(np.any(x[a]!=0,axis=0)&np.any(x[d]!=0,axis=0))
    chi=lambda sel:least(y,p,x,C,sel)
    control={t['job']:t for t in read(R/'example_spectra.csv')}
    spectra=[control[str(j)]for j in ids]
    out=dict(all_data=chi(k),mass=chi(groups[-1]))
    for (name,l,r),mask in zip(pairs,groups):
        a,c,joint=[chi(g)for g in [b==l,b==r,mask]]
        # Group Shapley values for a profiled quadratic. Both orders are
        # counted because of correlated images and common sky offsets.
        out[name]=joint
        out[l]=.5*(joint+a-c)
        out[r]=.5*(joint+c-a)
        out[l+'_alone']=a;out[r+'_alone']=c
        out[l+'_last']=joint-c;out[r+'_last']=joint-a
    np.testing.assert_allclose(out['all_data'],out['mass']+sum(out[n]for n,_,_ in pairs),atol=2.e-7)
    err=np.max(abs(out['all_data']-out['all_data'][0]-[float(t['delta_sky'])for t in spectra]))
    assert err<1.e-6
    rows=[]
    for i,j in enumerate(ids):
        r=spectra[i]
        phases=dict(job=int(j),model=r['model'],ecc=r['ecc'],sign=r['sign'],retained=r['retained'])
        v={k:float(z[i]-z[0])for k,z in out.items()}
        item=dict(**phases,**v,spectrum=float(r['delta_B']),total=v['all_data']+float(r['delta_B']))
        assert abs(item['total']-float(r['delta_total']))<1.e-6
        rows.append(item)
    table('example_costs',rows,write)
    print('Data groups',len(rows),'delta error',err)
if __name__=='__main__':build('--write'in sys.argv)
