"""Identify repeated outer states which dominate the joint three-body integral."""
import common_error as c
from bridge_pair import *
import gl_tilt
from pathlib import Path
def report(i,it=7):
    exact()
    r,m=divmod(i,2);O=gl_tilt.recover(m,r)
    X,M,w,t=O[:4]
    P,Z=c.group(None,'base',m,r,1,it)
    idx=P['sel'];x=P['x']
    np.testing.assert_allclose(M[idx,5],P['total'])
    np.testing.assert_allclose(O[4],Z)
    keep=np.ones(7,bool)
    s,t=[c.velocity(x,P['v'],P['cm'],a,keep) for a in (0.,300.)]
    core=P['log']-np.where(P['origin'],t,s)
    j=c.integrals(x,P['v'],P['cm'],np.where(P['origin'],t,s),keep,n=26)[300][0]
    rows=[]
    for label,logw in [('shared0',core+s),('half300',P['log']+j),('shared300',core+t)]:
        b=dy.probability(logw)
        q=np.bincount(idx,weights=b,minlength=len(X))
        a,=[a for a in c.read(c.R/f'cm_base_{m}_{r}_1_{it}.csv') if a['variant']==label]
        assert np.isclose(1./(q@q),float(a['ess_wide']))
        rank=-np.log(np.maximum(w,1.e-200))
        vals={'Z':M[:,21],'mass':M[:,5],'plx':M[:,7],'A':M[:,4],'wide':M[:,0],'ex':M[:,1],
              'noise':X[:,10+7*m],'err_old':M[:,14],'abs':M[:,15],'velocity':M[:,16]}
        if m:vals.update(Ap=M[:,8],Am=M[:,9],Ae=X[:,11],Acos=X[:,12])
        for z,u in enumerate(np.argsort(-q)[:12]):
            p=idx==u
            a=dict(it=it,m=m,r=r,variant=label,rank=z,source=u,wideESS=1./(q@q),n=int(p.sum()),sum=q[u],
                peak=max(b[p]),eff=q[u]**2/(b[p]@b[p]),old=w[u],boost=q[u]/w[u],
                per50=dy.quant(np.exp(P['sat'][p,0]),b[p],[.5])[0],
                frac50=dy.quant(np.exp(P['sat'][p,1]),b[p],[.5])[0])
            for k,y in vals.items():
                a[k]=y[u];a[k+'_pct']=w@(y<=y[u]);a[k+'_mean']=q@y
            rows.append(a)
    write('guide_weight_%d_%d_%d'%(m,r,it),rows)
    print(m,r,len(rows),max(t['sum'] for t in rows))
if __name__=='__main__':report(*map(int,sys.argv[1:]))

