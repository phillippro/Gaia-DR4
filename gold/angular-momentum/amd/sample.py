import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
from pathlib import Path
import sys
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'joint'))
from deficit import amd,group
import simulate as sim
import numpy as np,pandas as pd
def elements(M,r):
    bins=[[] for _ in range(8)]
    for cycle in range(100):
        for pair in (0,1):
            if min(map(len,bins[4*pair:4*pair+4]))>=128:continue
            n=7000
            a,b=np.exp(r.uniform(0,np.log(12),(2,n)))
            m,k=np.exp(r.uniform(np.log(.25),np.log(13),(2,n)))
            e,g=r.beta(.867,3.03,(2,n))
            if not pair:b*=0;k*=0;g*=0
            ok=(np.maximum(e,g)<.9)
            if pair:ok&=(a*(1+e)<b*(1-g))&(b-a>np.sqrt(12)*((m+k)/(3*1047.35*M))**(1/3)*(a+b)/2)
            cat=group(amd(m*np.sqrt(a),k*np.sqrt(b),e,g))
            for h in range(4):
                z=bins[4*pair+h]
                if len(z)<128:z.extend(np.stack([a,m,e,b,k,g],1)[ok&(cat==h)][:128-len(z)])
        if min(map(len,bins))>=128:break
    assert min(map(len,bins))==128
    return np.array(bins).reshape(-1,6)
sim.elements=elements
def init():
    sim.md.load()
    sim.observations.__globals__.update({k:v for k,v in vars(sim.md).items() if k!='observations'})
if __name__=='__main__':
    init()
    s=pd.read_csv(out.parent/'observations.csv',dtype={'name':str})
    names=list(s[s.name!='33636'].name)
    assert len(names)==489
    with sim.get_context('fork').Pool(6) as pool:results=list(pool.imap(sim.run,names))
    pd.concat([a for a,b in results],ignore_index=True).to_parquet(out/'trials.parquet')
    pd.DataFrame(sum([b for a,b in results],[])).to_csv(out/'screen.csv',index=False)
