"""Allow separate target-specific additive scatter and offsets in gate 7
and gates 8-9. The latter are all from one transit. This is a sensitivity
analysis conditioned on the reference gate 4 fit, not a calibration prior.
"""
import numpy as np
import json
from scipy.special import logsumexp
from scipy.linalg import block_diag
from gate_compare import blocks, read, take, CCD, compute, OUTPUT, summarize
from setup_fit import fitted
from gate_stars import OUT

SCALE=.20 # mas

def stats(parts,s):
    # These are unnormalized log densities in reported mas. The omitted
    # constant is identical for the matched physical and control fits.
    A=0.
    B=0.
    C=0.
    for v,diagonal,err in parts:
        w=1./(diagonal+s*s)
        a=w.sum(1)
        b=(w*err).sum(1)
        k=1.+a*v
        A=A+a/k
        B=B+b/k
        C=C+np.log(k)-np.log(w).sum(1)+(err*err*w).sum(1)-v*b*b/k
    prior=SCALE**2
    var=prior/(1.+prior*A)
    mu=var*B
    return -.5*C,-.5*(C+np.log1p(prior*A)-B*mu),mu,var


def direct(parts):
    # Cross-check the shared-mean integral against a dense joint Gaussian.
    worst=0.
    for s in (.0,.07,.30):
        zero,free,m,V=stats(parts,s)
        for i in range(5):
            z=np.hstack([r[i] for _,_,r in parts])
            cov=block_diag(*(np.diag(d[i]+s*s)+v[i] for v,d,r in parts))
            for mat,l in [(cov,zero),(cov+SCALE**2,free)]:
                log=-.5*(np.linalg.slogdet(mat)[1]+z@np.linalg.solve(mat,z))
                worst=max(worst,abs(log-l[i]))
    assert worst<2.e-8
    return float(worst)


def rule(parts,n):
    node,w=np.polynomial.legendre.leggauss(n)
    x=.8*(node+1.)
    prior=np.log(.8*w*np.sqrt(2./np.pi)/SCALE)-.5*(x/SCALE)**2
    z=np.asarray([stats(parts,s) for s in x]) # scale, statistic, draw
    zero=logsumexp(z[:,0]+prior[:,None],axis=0)
    m=z[:,1]+prior[:,None]
    free=logsumexp(m,axis=0)
    w=np.exp(m-free[None,:])
    moments=np.column_stack([w.T@x,w.T@(x*x),(w*z[:,2]).sum(0),(w*(z[:,2]**2+z[:,3])).sum(0)])
    return zero,free,moments


def integrate(parts):
    # The conditional likelihood already integrates each transit offset.
    # Two mutually exclusive subsets factor because they are disjoint
    # by transit and all other variables are fixed at the posterior draw.
    h=direct(parts)
    a,b,z=rule(parts,80)
    short=[(v[::47],d[::47],r[::47]) for v,d,r in parts]
    aa,bb,_=rule(short,160)
    error=float(max(abs(aa-a[::47]).max(),abs(bb-b[::47]).max()))
    assert error<1.e-5,error
    return a,b,z,dict(dense_error=h,quadrature_error=error)


def run(name):
    case=name.replace('_gate4','')
    model=fitted(case)
    data=read(name)
    c=CCD()
    g=c.group[c.good]
    gate=c.gate[c.good]
    select=np.isin(g,np.unique(g[gate!=4]))
    rows=model.rows[model.rows[:,1]==1][select]
    assert np.array_equal(g[select],rows[:,4])
    r=np.vstack([compute(rows,model.meta,take(data,slice(i,i+600)))[1]
                 for i in range(0,len(data['P_b']),600)])
    u=data['J_CCD']*.001
    j=data['J_Gaia']*.001
    vals={}
    groups=[]
    for z in [[7],[8,9]]:
        k=np.unique(g[np.isin(gate,z)])
        i=np.isin(g[select],k)
        assert set(gate[select][i])<=set(z+[4])
        groups.extend(k)
        p=blocks(r[:,i],rows[i,4],gate[select][i],rows[i,3],u,j)
        vals[z[0]]=integrate(p)
    assert len(set(groups))==len(groups)==5
    ln=vals[7][0]+vals[8][0]
    lb=vals[7][1]+vals[8][1]
    output={}
    for key,w in [('split_scale',ln),('split_bias',lb)]:
        a=summarize(data,w)
        a['scale_prior_mas']=SCALE
        a['offset_prior_mas']=SCALE if key=='split_bias' else 0.
        for g,(_,_,mom,test) in vals.items():
            q={'checks':test}
            if key=='split_bias':
                s,s2,b,b2=np.exp(w-logsumexp(w))@mom
                q.update(mean_scatter=1.e3*s,sd_scatter=1.e3*np.sqrt(s2-s*s),
                         mean_bias=1.e3*b,sd_bias=1.e3*np.sqrt(b2-b*b))
            a[str(g)]=q
        output[key]=a
        np.savez_compressed(OUT/f'{case}_{key}.npz',logw=w,chain=data['chain'])
        print(name,key,a['check'],a['m_b'][2],a['retro'],a['7'],a['8'],flush=True)
    (OUT/f'{case}_split.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    for case in ['extended_gate4','extended_gate4_gaia0']:run(case)
    from control_transfer import compare
    compare(('split_scale','split_bias'),'split_bf.json')
