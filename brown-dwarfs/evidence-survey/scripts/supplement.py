"""New system HD 13724, selected from archived GRAVITY coverage.
Refit pre-existing data first. No peak, guide offset or extra error is treated as astrometry.
"""
from draws import *
from sample import run
from check_model import validate
import sys
K='13724'
def go(i):
    if i==0:write('supplement_check',[validate(K)])
    rep,j=divmod(i,5)
    run(K,j,472115+i,[640,740,1080][rep],['rwalk','rslice','rwalk'][rep],[1.,.9,1.05][rep],
        'base',None,'supplement',.055,74+rep*10)
def summarize():
    z=[];summary=[];preds=[]
    obs=list(csv.DictReader(open(D/'gravity'/'additional.csv')))
    dates=[float(r['mjd']) for r in obs if r['hd']==K]
    m=Model(K);d=m.d
    for j,h in enumerate(HOSTS):
        X,M,w,l,Z,E=load(K,j,['supplement'],3);z.append(l)
        k=dict(hd=K,model=j,logz=l,dlnz=l-z[0],spread=np.ptp(Z),z1=Z[0],z2=Z[1],z3=Z[2],nom=np.linalg.norm(E)/len(E),ess=ess(w))
        for name,a in [('a',0),('e',1),('mass',5),('plx',7)]:
            for tag,value in zip(['16','50','84'],quant(M[:,a],w,[.16,.50,.84])):k[name+tag]=value
        summary.append(k)
        rel,A,B=predict(m,X,h,np.array(dates))
        for i,t in enumerate(dates):
            q=rel[:,i,:2]
            p=dict(hd=K,model=j,mjd=t)
            for a,x in [('e',q[:,0]),('n',q[:,1]),('de',q[:,0]-rel[:,1,0]),('dn',q[:,1]-rel[:,1,1])]:
                for tag,value in zip(['05','16','50','84','95'],quant(x,w,[.05,.16,.50,.84,.95])):p[a+tag]=value
            C=np.cov(q.T,aweights=w);p.update(ee=C[0,0],nn=C[1,1],en=C[0,1])
            preds.append(p)
    write('supplement',summary);write('supplement_positions',preds)
if __name__=='__main__':
    if sys.argv[1]=='summary':summarize()
    else:go(int(sys.argv[1]))

