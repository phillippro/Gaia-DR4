import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys
import numpy as np,pandas as pd
from multiprocessing import get_context
from deficit import T,solar
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'joint'))
os.chdir(root.parent/'joint')
from population import posterior
os.chdir(root)
z=dict(np.load('response.npz'))
grid=z['grid']
scenarios=[('reference','base','y',.5,[1,1,1]),('flat','base','y',.5,[2.1,.75,.15]),('tilted','base','y',.5,[.15,2.1,.75]),('sparse','base','y',.2,[1,1,1]),('uniform','base','y',1,[1,1,1])]
scenarios+=[(k,a,y,.5,[1,1,1]) for k,a,y in [('light','light','y'),('heavy','heavy','y'),('tight','strict','tight'),('even','even','y'),('odd','odd','y'),('m16','base','lo'),('m84','base','hi'),('e16','base','elow'),('e84','base','ehigh'),('fixed','base','fixed'),('ignore_poles','base','y')]]
def quantile(x):return np.quantile(x,[.025,.5,.975],axis=0)
def work(arg):
    i,h=arg;model,a,y,alpha,tilt=scenarios[i];sel=z['solar'] if h==0 else np.ones(len(z['names']),bool)
    A=z[a][sel];Y=z[y][sel]
    if model=='ignore_poles':
        A[:,:,5:9]+=A[:,:,9:];A[:,:,9:]=0;Y[Y>=9]-=4
    V=posterior(A,Y,seed=1001+100*h+i,alpha=alpha,tilt=tilt,steps=1800,chains=6)
    U=V.reshape(-1,V.shape[-1]);b=U[:,1,None]
    W=U[:,18:]/b
    assert np.allclose(W.sum(1),1)
    C=z[a+'cdf'][h];t=grid.searchsorted(T)
    pair=W@C[4:,t];single=U[:,10:14]@C[:4,t]
    host=single*(1-b[:,0])+pair*b[:,0]
    curves=[];sample=['solar','all'][h]
    if i==0:
        for kind,v in [('pairs',W@C[4:]),('singles',U[:,10:14]@C[:4])]:
            curves.extend([[sample,kind,x,*q] for x,q in zip(grid,quantile(v).T)])
    rows=[]
    for key,val in [('pairs',pair),('singles',single),('hosts',host),('pair_floor',U[:,14]),('fraction_pairs',b[:,0]),('eight_threshold',W@C[4:,grid.searchsorted(solar(slice(0,8))[1])]),('old_threshold',W@C[4:,grid.searchsorted(.00136101387)])]:
        chain=val.reshape(V.shape[:2]);rh=np.sqrt(1-1/len(chain)+chain.mean(0).var(ddof=1)/chain.var(0,ddof=1).mean())
        rows.append([sample,model,key,*quantile(val),val.mean(),rh])
    return rows,curves
if __name__=='__main__':
    with get_context('fork').Pool(5) as p:results=p.map(work,[(i,h) for h in range(2) for i in range(len(scenarios))])
    pd.DataFrame(sum([a for a,b in results],[]),columns='sample model metric lo median hi mean Rhat'.split()).to_csv('ranks.csv',index=False)
    pd.DataFrame(sum([b for a,b in results],[]),columns='sample group D lo median hi'.split()).to_csv('cdf.csv',index=False)
