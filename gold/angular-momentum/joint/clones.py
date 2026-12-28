"""Check observability of an exact JS population at one solar mass."""
import simulate as sim
from simulate import *
def draw(x,r,n):
    global_clone=[5.204,1,.0489,9.583,.2994,.0565]
    E=np.tile(global_clone,(n,1))
    L=[[*E[:,k:k+3].T,r.uniform(-1,1,n),*r.uniform(0,2*np.pi,(3,n))] for k in [0,3]]
    c=L[0][3];O=L[0][5];s=np.sqrt(1-c*c)
    d=np.deg2rad(1.25);v=r.uniform(0,2*np.pi,n)
    L[1][3]=c*np.cos(d)-s*np.sin(d)*np.cos(v)
    L[1][5]=O+np.arctan2(np.sin(d)*np.sin(v),s*np.cos(d)+c*np.sin(d)*np.cos(v))
    sim.tilt=np.full(n,1.25);sim.labels=np.full(n,17)
    return np.full(n,4),L
def one(name):
    x=observations(name);x.M=1.;r=np.random.default_rng(671090+int(x.row.hip))
    st,L,P,V,Y=I.simulate(x,512,r)
    out=blind(x,V,Y);rec=I.hits(out,*P)
    return [name,*np.bincount(rec,minlength=4)]
if __name__=='__main__':
    I.draw=draw
    md.load();observations.__globals__.update({k:v for k,v in vars(md).items() if k!='observations'})
    names=np.load(root/'joint.npz')['names']
    with get_context('fork').Pool(5) as pool:results=pool.map(one,names)
    a=pd.DataFrame(results,columns=['name','none','J','S','both'])
    print(a.sum(numeric_only=True))
    a.to_csv(root/'clones.csv',index=False)
