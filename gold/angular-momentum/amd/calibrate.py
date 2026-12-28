from sample import *
from deficit import T,solar
init()
def read(path):return pd.read_csv(path,dtype={'name':str})
d=pd.read_parquet(out/'trials.parquet')
names=d.name.unique()
n=len(names)
assert n==489 and len(d)==n*18*128
s=read(out.parent/'observations.csv').set_index('name').loc[names]
t=read(out/'screen.csv')
f=read('results/masses.csv').query("fit=='nom'").set_index(['name','idx'])
u=read('results/flexible_orbits.csv').rename(columns={'j':'idx'}).set_index(['name','idx'])
for k in ['a','e','m16','m50','m84']:f.loc[u.index,k]=u[k if k.startswith('m') else k+'50']
t=t.join(f[['a','e','m16','m50','m84']],on=['name','idx']).join(u[['e16','e84']],on=['name','idx'])
for name in t[t.m50.isna()].name.unique():
    x=sim.observations(name);ms=sim.fit.draw(x,8702)[0]
    for i,p in enumerate(x.planets):
        t.loc[(t.name==name)&(t.idx==int(p.j)),['a','e','m16','m50','m84']]=[p.a,p.orb[1],*np.quantile(ms[:,i],[.16,.5,.84])]
assert t.m50.notna().all()
t.to_csv(out/'signals.csv',index=False)
def observed(hit='hit',mass='m50',ecc='e'):
    v=t[(t[hit]>0)&(t[mass]>=.25)&(t[mass]<13)&(t.a>=1)&(t.a<12)].copy()
    v['w']=v[mass]*np.sqrt(v.a)
    v['l']=v.w*np.sqrt(1-v[ecc].fillna(v.e)**2)
    b=v.groupby('name').agg(n=('idx','size'),w=('w','sum'),l=('l','sum'),proxy=('proxy','mean')).reindex(names)
    b['floor']=1-b.l/b.w
    b['y']=np.where(b.n.isna(),0,1+group(b.floor)+4*(b.n==2)*(1+(b.proxy>30).astype(int)))
    if (hit,mass,ecc)==('hit','m50','e'):
        b['M']=s.M;b.to_csv(out/'observed.csv')
        print(b[b.n==2]);print(b.y.value_counts())
    return b.y.values
m=d.m0.values*np.sqrt(d.a0.values);k=d.m1.values*np.sqrt(d.a1.values)
m[d.cell==0]=1
D=amd(m,k,d.e0.values,d.e1.values,d.angle.values)
F=amd(m,k,d.e0.values,d.e1.values)
assert np.all(D>=F-1e-12)
assert np.all(group(F[d.cell.between(1,16)])==(d.cell[d.cell.between(1,16)].values-1)%4)
grid=np.unique(np.r_[np.geomspace(.00001,1,161),T,solar(slice(0,8))[1],.00136101387,.005,.03])
def response(rec='rec',power=0,split=None):
    v=d[rec].values
    a=v%2;b=v//2
    y=np.where(v==0,0,1+group(amd(np.where(v==0,1,a*m),b*k,d.e0.values,d.e1.values))+4*(v==3)*(1+(d.proxy.values>30).astype(int)))
    w=(np.maximum(d.m0.values,.25)*np.where(d.m1>0,d.m1,1))**power
    if split is not None:w*=np.arange(len(d))%2==split
    index=np.arange(len(d))//128*13+y
    A=np.bincount(index,weights=w,minlength=n*18*13).reshape(n,18,13)[:,:17]
    A/=A.sum(2,keepdims=True)
    size=128 if split is None else 64
    A=(size*A+2*A.mean(0))/(size+2)
    def ecdf(mask):
        ix=np.repeat(mask,18*128)&d.cell.between(1,16).values
        keys=(d.cell.values[ix]-1)*len(grid)+np.searchsorted(grid,D[ix])
        H=np.bincount(keys,weights=w[ix],minlength=16*len(grid)).reshape(16,-1)
        return H.cumsum(1)/H.sum(1)[:,None]
    return A,np.stack([ecdf(s.M.between(.9,1.1).values),ecdf(np.ones(n,bool))])
data={}
for key,kw in [('base',{}),('light',dict(power=-.5)),('heavy',dict(power=.5)),('even',dict(split=0)),('odd',dict(split=1)),('strict',dict(rec='tight'))]:
    data[key],data[key+'cdf']=response(**kw)
data.update(names=names.astype(str),solar=s.M.between(.9,1.1).values,grid=grid,y=observed(),tight=observed('tight'),lo=observed(mass='m16'),hi=observed(mass='m84'),elow=observed(ecc='e16'),ehigh=observed(ecc='e84'),fixed=observed(ecc='emin'))
np.savez_compressed(out/'response.npz',**data)
print('noise',d[d.cell==0].trigger.mean())
print('lowD fraction by inclination',data['basecdf'][0,4::4,np.searchsorted(grid,T)])
print('both',data['base'][data['solar'],5:,5:].sum(2).mean(0))
