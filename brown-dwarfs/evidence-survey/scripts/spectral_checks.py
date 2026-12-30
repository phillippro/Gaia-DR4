"""Anchor companion predictions to the conditional mean velocity of Gaia RVS.
An offset shared by the absolute companion velocities is unknown. A single
measurement cannot discriminate dynamical models with a free zero point.
"""
import sys
from archival import *
def main(i):
    tag=['baseline','season','HD33632'][i];k='33632' if i==2 else '72946';m=Model(k)
    with open(D/'inputs'/'ztimes.csv') as f:meta=[r for r in csv.DictReader(f) if r['hd']==k]
    t=np.array([float(r['mjd']) for r in meta])
    rows=[];odds=[]
    for j,h in enumerate(HOSTS[:4 if i==1 else 5]):
        folder=[('main','slice'),('scale%02d'%(16+j),),('added',)][i]
        X,M,w,z,*_=load(k,j,folder,2);rng=np.random.default_rng(500022+11*i+j)
        sel=resamp(w,32768,rng);x=X[sel]
        p0=[];var=[];A=[];B=[]
        for u in np.array_split(x,32):
            a,b=gaia_anchor(m,u,h)
            rel,r,s=predict(m,u,h,t)
            A.extend(r[:,:,2]);B.extend(s[:,:,2]);p0.extend(a);var.extend(b)
        p0=np.array(p0);var=np.array(var)
        offset=p0+np.sqrt(var)*rng.normal(size=len(p0));A=np.array(A);B=np.array(B)
        for v,rr in enumerate(meta):
            r=dict(scenario=tag,hd=k,model=j,mjd=rr['mjd'],obs=rr['tag'])
            for n,y in [('systemic',offset),('A',A[:,v]+offset),('B',B[:,v]+offset),('difference',B[:,v]-A[:,v])]:
                for lab,a in zip(['025','16','50','84','975'],np.quantile(y,[.025,.16,.50,.84,.975])):r[n+lab]=a
            rows.append(r)
        if i==2:
            for sig in [0.,100.,300.,1000.,3000.,1.e8]:
                V=var+sig**2+float(meta[0]['err'])**2
                r=p0+B[:,0]-float(meta[0]['obs'])
                l=-.5*(r*r/V+np.log(2*np.pi*V))
                gain=logsumexp(l)-np.log(len(l))
                odds.append(dict(scenario=tag,hd=k,model=j,offset=sig,base=z,ln_gain=gain,updated=z+gain,ess=ess(probability(l))))
    write('velocity_supp_%d'%i,rows)
    if odds:write('velocity_33632',odds)
    print(rows[0])
if __name__=='__main__':main(int(sys.argv[1]))

