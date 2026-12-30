"""Are the other event-window visits equally discrepant?
For each scalar G visit i, downdate the joint quadratic form by its conditional
innovation, then re-integrate the flux and importance-weight the shapes.
These are correlated diagnostics and cannot be multiplied.
"""
from prediction import *
from binaries import alpha
from run_binary import load,SETS
from types import SimpleNamespace
from scipy.special import softmax

def sample(name,ev):
    nd=Nodes(ev)
    if name=='binary':
        d=load('base',SETS['base'])
        for j in range(0,len(d['x']),512):
            s=slice(j,j+512)
            x=d['x'][s]
            h=d['baseline'][s]*spectrum(alpha(x))[:,nd.bi]
            yield h,np.full(len(x),1.1),d['offset'][s],d['block'][s]
    else:
        p=get_proposal(name)
        for i in range(8):
            u,c=proposal_draw(p,11,197106+i*41051)
            for j in range(0,len(u),512):
                x=ndtr(u[j:j+512])
                h,d=shape(nd,name,x)
                yield h,d['cap'],c[j:j+len(x)],np.full(len(x),i)
def make(ev,name):
    m=ev.m
    w=cho_solve(cho_factor(ev.C),np.eye(len(ev.t)))
    s=1/np.sqrt(np.diag(w)[m:])
    k=w[m:]*s[:,None]
    y=k@ev.y
    parts=[]
    for h,cap,c,b in sample(name,ev):
        q=np.einsum('ij,ij->i',h@w,h)
        z=h@(w@ev.y)
        inn=h@k.T
        parts.append((q,z,inn,cap,c,b))
    q,z,inn,cap,c,b=map(np.concatenate,zip(*parts))
    out=[]
    for i,sig in enumerate(s):
        j=i+m
        obs=ev.flux[j]
        zero=obs-sig*y[i]
        a=inn[:,i]
        q0=q-a*a;z0=z-a*y[i]
        scale=.5 if not np.isfinite(cap[0]) else np.inf
        ll,mu,se=integrate(q0,z0,cap,scale)
        joint=integrate(q,z,cap,scale)[0]
        wt=softmax(ll+c)
        keep=wt>1e-17
        info=SimpleNamespace(sd=sig,zero=zero)
        ctr,sdev,p=components(info,mu[keep],se[keep],a[keep],cap[keep],wt[keep],0.)
        cdf=p@ndtr((obs*U-ctr)/sdev)
        density=joint-ll-.5*y[i]**2-np.log(np.sqrt(2*np.pi)*sig*U)
        ln=logsumexp(joint+c)-logsumexp(ll+c)-.5*y[i]**2-np.log(np.sqrt(2*np.pi)*sig*U)
        ls=block_averages(density+ll+c,b)-block_averages(ll+c,b)
        out.append(dict(name=name,visit=ev.ids[j],day=ev.t[j],obs=obs*U,mean=p@ctr,tail=cdf,
                        score=ln,ESS=ess(wt),min_replica=ls.min(),max_replica=ls.max(),
                        two_sided=2*min(cdf,1.-cdf)))
    return out
def main():
    ev=Event()
    out=[]
    for name in ['pspl','unrelated','binary']:
        vv=make(ev,name)
        out.extend(vv)
        print(name,[(r['visit'],round(r['score'],3),round(r['tail'],5),int(r['ESS'])) for r in vv],flush=True)
        write('leave_visit.csv',out)
if __name__=='__main__':main()
