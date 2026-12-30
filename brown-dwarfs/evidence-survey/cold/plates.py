"""Local PS1 plates with leave-one-reference-out validation.
All offsets and variance checks exclude A and B. The Gaia targets set
only the search cone and the coordinates of the tangent origin.
"""
from select_list import P,rd,save
from collections import defaultdict
import numpy as np
F=P/'field'
def quad_form(X,L):
    return np.einsum('ij,jk,ik->i',X,L,X)
def properties(r,ref=True):
    g=float(r['color'])-.9
    if ref:x,y=float(r['east'])/120000.,float(r['north'])/120000.
    else:x=y=0.
    a,b=float(r['ze']),float(r['zn'])
    # A modest independent prior for the gradient and the unknown colour
    # response in each image, plus one along the zenith.
    A=np.array([1.,x,y,g])
    return np.block([[A,np.zeros_like(A),g*a],[np.zeros_like(A),A,g*b]])
def noise(r,ref=True):
    e=max(float(r['psf']),float(r['formal']))
    return np.sqrt(e*e+10.**2+(float(r['extra'])**2 if ref else 0.))
def solve(A,X,S):
    prior=np.diag(1./np.array([200.,10.,10.,11.]*2+[25.])**2)
    w=S**-2;B=A.reshape(-1,9);z=X.ravel()
    for t in range(6):
        D=B.T*np.repeat(w,2)
        V=np.linalg.inv(D@B+prior)
        m=V@(D@z)
        rad=np.linalg.norm(X-A@m,axis=1)/S
        w=np.minimum(1.,2.15/np.maximum(1.e-9,rad))/S**2
    return m,V
def points(B,U,V,x,s):
    shift=B@U;off=B@V@B.T
    delta=x-shift
    W=np.linalg.cholesky(off+np.eye(2)*s*s)
    z=np.linalg.solve(W,delta)
    return dict(de=shift[0],dn=shift[1],var_e=off[0,0],var_n=off[1,1],cov=off[0,1],noise=s,
      east0=delta[0],north0=delta[1],whE=z[0],whN=z[1],z=np.linalg.norm(z))
def main(F=F,skip_low=False):
    R=defaultdict(list);alt=defaultdict(list)
    for r in rd(F/'references.csv'):
        R[r['key'],r['im']].append(r)
        alt[r['key'],r['mjd']].append(r)
    tests=[];target=[]
    for o in rd(F/'raw.csv'):
        if o['good']!='1':continue
        key=o['key'];g=R[key,o['im']]
        use=len(g)<6 and len(alt[key,o['mjd']])>len(g)
        if use:g=alt[key,o['mjd']]
        if len(g)<5:
            if skip_low:continue
            raise ValueError(o['det'])
        A=np.array([properties(r)for r in g])
        S=np.array([noise(r)for r in g])
        X=np.array([[float(r['dx']),float(r['dy'])]for r in g])
        assert not set([o['id']])&set(r['id']for r in g)
        for i,r in enumerate(g):
            w=np.arange(len(g))!=i
            u,v=solve(A[w],X[w],S[w])
            d=points(A[i],u,v,X[i],S[i])
            tests.append(dict(key=key,mjd=o['mjd'],id=r['id'],im=r['im'],color=r['color'],band=r['band'],nref=len(g)-1,**d))
        u,v=solve(A,X,S)
        d=points(properties(o,False),u,v,np.array([float(o['east']),float(o['north'])]),noise(o,False))
        for r in ('z','whE','whN'):d.pop(r)
        d.update(fallback=int(use),nref=len(g),nred=sum(float(r['color'])>1.1 for r in g),
                  med_e=np.median(X[:,0]),med_n=np.median(X[:,1]))
        target.append(dict(**o,**d))
    save(F/'residuals.csv',tests);save(F/'corrected.csv',target)
    cs=[]
    for key in sorted(set(r['key']for r in tests)):
        x=[r for r in target if r['key']==key]
        for band in ['*','r','i','z','y']:
            for g in ['all','red','faint']:
                q=[r for r in tests if r['key']==key and band in ('*',r['band']) and
                    (g=='all' or g=='red' and float(r['color'])>=1.10 or g=='faint' and r['noise']>=20.)]
                if not q:continue
                rr=np.array([[r['east0'],r['north0']] for r in q])
                z=np.array([[r['whE'],r['whN']]for r in q]);dist=np.linalg.norm(z,axis=1)
                # Test how well repeated visits to the SAME star predict a
                # constant error after projection. Do not count them as iid.
                groups=defaultdict(list)
                for i,r in enumerate(q):groups[r['id']].append(i)
                loc=np.array([np.median(rr[inds],axis=0)for inds in groups.values()if len(inds)>=4])
                cs.append(dict(key=key,band=band,control=g,n=len(rr),stars=len(groups),n4=len(loc),medE=np.median(rr[:,0]),
                   medN=np.median(rr[:,1]),sigma=np.median(abs(z))/.67449,
                   frac1=np.mean(abs(z)<=1.),frac2=np.mean(abs(z)<=2.),frac3=np.mean(abs(z)>3.),
                   r95=np.percentile(dist,95),bias68=np.percentile(np.linalg.norm(loc,axis=1),68) if len(loc)else '',
                   n_target=len(x),n_nights=len(set(int(float(r['mjd']))for r in x))))
                if band=='*':
                    a=cs[-1]
                    print(key,g,len(q),*[round(a[y],3)if a[y]!=''else '-'for y in ('sigma','frac1','frac2','frac3','r95','medE','medN','bias68')],flush=True)
    save(F/'validation.csv',cs)
if __name__=='__main__':main()
