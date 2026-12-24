"""Predict and reincorporate the 25 non-gate-4 CCDs, preserving shared transit errors."""
import json
import numpy as np
from scipy.special import logsumexp
from predictions import make,read,OUTPUT, take, q
from epoch import CCD
from predictive import compute
from sensitivity import summarize

def blocks(r,g,gate,error,u,j):
    rows=[]
    for t in np.unique(g):
        other=(g==t)&(gate!=4)
        subset=(g==t)&(gate==4)
        if not other.any():continue
        # Normal conjugate conditional for the common shift given retained CCDs.
        w=1/(error[subset]**2+u[:,None]**2)
        V=j**2/(1+j**2*w.sum(1))
        mean=V*(w*r[:,subset]).sum(1)
        rows.append((V,error[other]**2+u[:,None]**2,r[:,other]-mean[:,None]))
    return rows

def ll(parts,x):
    ans=0.
    for V,D,b in parts:
        W=1./(D+x**2);k=1+V*W.sum(1)
        ans+=np.log(k)-np.log(W).sum(1)+(b*b*W).sum(1)-V*((W*b).sum(1))**2/k
    return -.5*ans
def check(parts,r,g,gate,e,u,j):
    errors=[]
    for i in range(8):
        for x in (0.,.2):
            val=ll([(a[i:i+1],b[i:i+1],c[i:i+1]) for a,b,c in parts],x)[0]
            cov=np.diag(e**2+u[i]**2+x**2*(gate!=4))+(g[:,None]==g[None,:])*j[i]**2
            direct=0.
            for sign,subset in [(-1,np.ones(len(e),bool)),(1,gate==4)]:
                C=cov[np.ix_(subset,subset)]
                y=r[i,subset]
                direct+=sign*.5*(np.linalg.slogdet(C)[1]+y@np.linalg.solve(C,y))
            errors.append(abs(direct-val))
    assert max(errors)<1.e-8
    return max(errors)
def run(source='joint_gate4'):
    from setup_fit import fitted
    prefix='' if source=='joint_gate4' else source.replace('_gate4','')+'_'
    m=fitted(source.replace('_gate4',''))
    c=CCD()
    gate=c.gate[c.good];t=c.group[c.good]
    idx=np.isin(t,np.unique(t[gate!=4]))
    rows=m.rows[m.rows[:,1]==1][idx]
    assert (rows[:,4]==t[idx]).all() and np.sum(gate[idx]!=4)==25
    d=read(source)
    n=len(d['P_b'])
    r=[]
    for i in range(0,n,600):r.append(compute(rows,m.meta,take(d,slice(i,i+600)))[1])
    rr=np.vstack(r);j=d['J_Gaia']*.001;u=d['J_CCD']*.001
    g=rows[:,4];e=rows[:,3]
    parts=blocks(rr,g,gate[idx],e,u,j)
    result={'max_loglike_dense_error':check(parts,rr,g,gate[idx],e,u,j),'n_mixed':len(parts)}
    # Integrate over a descriptive extra scale with a half-N(0,200 uas) prior.
    def rule(order,ix,scale=.20):
        f,w=np.polynomial.legendre.leggauss(order)
        x=(f+1)*.65
        logmeasure=np.log(.65*w*np.sqrt(2/np.pi)/scale)-.5*(x/scale)**2
        use=[(a[ix],b[ix],c[ix]) for a,b,c in parts]
        prob=np.vstack([ll(use,s)+l for s,l in zip(x,logmeasure)])
        return logsumexp(prob,axis=0),prob,x
    s=slice(None,None,30)
    delta=rule(64,s)[0]-rule(128,s)[0]
    result['max_log_quadrature_error']=float(abs(delta).max())
    assert abs(delta).max()<1.e-5
    for k in [0,.2]:
        if k:
            logw,L,x=rule(64,slice(None),scale=k)
            prob=np.exp(logsumexp(L,axis=1)-logsumexp(L))
            result['extra_uas']=np.interp([.025,.16,.50,.84,.975],np.cumsum(prob)-.5*prob,x*1000).tolist()
        else:logw=ll(parts,0.)
        z=summarize(d,logw)
        z['replications']=[summarize(take(d,d['chain']%4==h),logw[d['chain']%4==h])['retro'] for h in range(4)]
        print('extra',k,z['check'],z['i_b'],z['m_b'],z['retro'],flush=True)
        name='extra' if k else 'restore'
        result[name]=z
        np.savez_compressed(OUTPUT/f'{prefix}gate_{name}.npz',logw=logw)
    (OUTPUT/(prefix+'gate_compare.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    import sys
    run(*sys.argv[1:])
