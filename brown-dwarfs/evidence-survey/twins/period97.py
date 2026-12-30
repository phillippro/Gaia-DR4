"""Follow-up to a 97.5 d mode seen in one Luhman 16 reduction and seed.
Subdivide only the added host period. The other seven-parameter orbit,
if present, retains its original prior. Conditional ratios must be
weighted by the original prior widths. Never quote the selected-window
evidence as that of a blind search.
"""
import search as base
from likelihood import *
from scipy.stats import qmc
import sys
LO,HI=93.,102.
start=np.log(LO/10.)/np.log(30.);end=np.log(HI/10.)/np.log(30.)
M=end-start
D97=P/'m97'
D97.mkdir(exist_ok=True)
kinds=['exblue','bluefull','bluestamps','extended','colour','colflc','blue','robust','exnoRV','gaia','double']
keys=[k+'-'+u+b for k in kinds for u in ('in','out') for b in 'BA']
base.CASES+=keys
old=base.root
def name(c,j,r):return D97/('s_%s_%d_%d.csv'%(c,j,r))
def out(c,j,r):return D97/('e_%s_%d_%d.csv'%(c,j,r))
def restrict(v,win):
    if win:return start+v*M
    # The two disjoint intervals cover exactly the remainder.
    x=v*(1.-M)
    return np.where(x<start,x,x+M)
class Interval(Likelihood):
    def __init__(self,label,k):
        c,f=label.split('-');super().__init__(c,k)
        self.h=int(f[-1]=='B');self.on=f.startswith('in')
        assert self.h in self.planets
        self.index=self.dim-7*(len(self.planets)-self.planets.index(self.h))
    def mapping(self,u):
        x=u.copy();x[self.index]=restrict(u[self.index],self.on)
        return x
    def vector(self,u):
        return super().vector(self.mapping(u))
def proof():
    rows=[]
    for side in 'BA':
        for fix in ['in','out']:
            key='exblue-'+fix+side
            h=int(side=='B');k=1<<h
            x=Interval(key,k);y=Likelihood('exblue',k)
            with np.load(old('exblue',k,0)) as s:Z=s['U'][-60:]
            v=[]
            for l,z in enumerate(Z):
                z[x.index]=(l+.5)/len(Z)
                a,p,_=x.get(z);b,q,_=y.get(x.mapping(z))
                assert np.allclose(p,q) and a==b
                assert (LO<=p[14+7*h]<=HI)==x.on
                v.append(p[14+7*h])
            rows.append(dict(key=key,n=len(Z),minimum=min(v),maximum=max(v),prior=M if x.on else 1-M))
    grid=(np.arange(200000)+.5)/2.e5
    p=lambda u:np.mean(np.exp(u))
    assert abs(M*p(restrict(grid,True))+(1-M)*p(restrict(grid,False))-(math.e-1))<2.e-7
    write(D97/'proof.csv',rows);print(rows,flush=True)
def compare(label,k,r,n):
    c,tag=label.split('-');h=int(tag[-1]=='B');j=k-(1<<h)
    a,b=Likelihood(c,j),Interval(label,k)
    rep=r%2
    seed=271004+base.CASES.index(label)*1000+100*k+r
    rng=np.random.default_rng(seed)
    def take(c,j,r):
        with np.load(old(c,j,r)) as s:
            ids=rng.choice(len(s['w']),n,p=s['w'])
            return s['U'][ids],s['ll'][ids],float(s['logz'])
    z,x,za=take(c,j,rep);p,y,zb=take(label,k,r)
    l=b.index
    u=qmc.Sobol(7,scramble=True,seed=seed).random_base2(int(np.log2(n)))
    v=base.logvalues(b,base.add_block(z,u,l))-x
    w=y-base.logvalues(a,np.c_[p[:,:l],p[:,l+7:]])
    def bar(v,w):
        try:return base.bar(v,w)
        except ValueError:return np.nan,0.
    bf,ov=bar(v,w);A=bar(v[:n//2],w[:n//2])[0];B=bar(v[n//2:],w[n//2:])[0]
    pr=M if b.on else 1.-M
    row=dict(case=c,h=tag[-1],part=tag[:-1],r=r,base_rep=rep,j=j,k=k,n=n,prior=pr,
        nested=zb-za,bridge=bf,overlap=ov,half=abs(A-B),gap=zb-za-bf,
        nested_weighted=zb-za+np.log(pr),bridge_weighted=bf+np.log(pr))
    print(row,flush=True);write(out(label,k,r),[row])
if __name__=='__main__':
    if sys.argv[1]=='proof':proof()
    else:
        i=int(sys.argv[1]);a=sys.argv[2].split(',')
        z,which=a[i%len(a)].split(':')
        k=int(which);r=i//len(a)+int(sys.argv[4])
        base.name=name;base.Likelihood=Interval
        base.one(z,k,r,int(sys.argv[3]));compare(z,k,r,int(sys.argv[5]))

