"""Local normal versus t threshold when a common scale must be estimated."""
from common import *
import numpy as np
from scipy.stats import t,nct,norm
def checks():
    out=[]
    for plan in ['late','early','full']:
        r=[v for v in read(O/'cd_visits.csv')if v['plan']==plan]
        a=np.array([float(q['g']) for q in r])
        x=np.array([float(q['bjd_tdb']) for q in r])
        for model in ['constant','trend']:
            z=a-np.mean(a)
            if model=='trend':
                u=x-np.mean(x)
                z-=u*(u@z)/(u@u)
            L=np.linalg.norm(z)
            df=len(z)-(2 if model=='constant'else 3)
            for sig in [75,100,125,150,200]:
                for amp in [0,120,222,318.48]:
                    delta=amp*L/sig
                    pz=norm.sf(norm.isf(.01)-delta)
                    pt=nct.sf(t.isf(.01,df),df,delta)
                    out.append(dict(plan=plan,model=model,sigma=sig,K=amp,df=df,se=fmt(sig/L),
                                    p_known=fmt(pz,5),p_estimated=fmt(pt,5),upper95_if_zero_z=fmt(norm.isf(.05)*sig/L),
                                    upper95_if_zero_t=fmt(t.isf(.05,df)*sig/L)))
    save(O/'cd_scatter.csv',out)
if __name__=='__main__':checks()
