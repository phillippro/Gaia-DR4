"""Independent long-baseline controls for the bright-star survey."""
import hipmap as hm
from hipmap import *
from collections import defaultdict
N=P/'near';hm.X=N/'hip';hm.X.mkdir(exist_ok=True)
labels={r['source_id']:r for r in rd(N/'sample.csv')}
def cross():
    hip,kind,x,y,pi,pm,pn,se,sn,sp,n=np.loadtxt(CAT,skiprows=1,usecols=(0,1,4,5,6,7,8,9,10,11,14)).T
    c=np.cos(x);s=np.sin(x);a=np.cos(y);b=np.sin(y)
    t=26.25*math.pi/(180.*3600.e3)
    cart=np.c_[a*c-t*(s*pm+c*b*pn),a*s+t*(c*pm-s*b*pn),b+t*a*pn]
    search=cKDTree(cart/np.linalg.norm(cart,axis=1)[:,None])
    visits=defaultdict(list)
    for r in rd(N/'unique.csv'):visits[r['source_id']].append(r)
    rows=[]
    for sid,z in labels.items():
        a,d=np.deg2rad(vec(z,'ra dec'));T=matrix(a,d)
        dist,i=search.query(T[2],2);k=i[0]
        F=T@matrix(x[k],y[k]).T;off=F[:2,2]/F[2,2]*(3.6e6*180/math.pi)
        L=dist*206264806.247
        if len(visits[sid])>=20:
            day,u,v,r,pf,col=np.array([vec(r,'t u v y pf colour')for r in visits[sid]]).T
            pred=np.linalg.lstsq(np.c_[u,v,u*day/365.25,v*day/365.25,col,pf],r,rcond=None)[0]
            mu=vec(z,'pmra pmdec')if z['pmra']else pred[2:4]
            back=np.linalg.norm(off+26.25*mu)
            dpar=float(z['parallax']or pred[5])-pi[k]
        else:back=1.e12;dpar=0.
        row=dict(key=sid,field=z['field'],role='A',id=sid,mag=z['phot_g_mean_mag'],hip=int(hip[k]),sol=int(kind[k]),
            sep=L[0],back=back,next=L[1],dpar=dpar,epar=sp[k],n=int(n[k]),nGaia=len(visits[sid]),
            candidate=int(min(L[0],back)<1000. and max(L[0],back)<3500. and L[1]>1.e4))
        rows.append(row)
    save(hm.X/'matches.csv',rows)
    out=[r for r in rows if r['candidate']]
    assert len({r['hip']for r in out})==len(out)
    for key in sorted({r['field']for r in rows}):
        take=[r for r in out if r['field']==key]
        print(key,len(take),sum(r['sol']==5 for r in take),max([r['sep'] for r in take]or[0]),flush=True)
    return out
if __name__=='__main__':
    v=cross()
    if len(sys.argv)>1:
        extract(Path(sys.argv[1]),v)
        process(v,cats=labels)
