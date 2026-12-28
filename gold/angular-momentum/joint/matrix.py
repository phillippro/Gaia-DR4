from simulate import *
d=pd.read_parquet(root/'trials.parquet')
s=pd.read_csv(root.parent/'observations.csv',dtype={'name':str}).set_index('name')
names=d.name.unique()
assert len(names)==192 and len(d)==192*18*128
def read(path):return pd.read_csv(path,dtype={'name':str})
t=read(root/'screen.csv')
f=read('results/masses.csv').query("fit=='nom'").set_index(['name','idx'])
u=read('results/flexible_orbits.csv').rename(columns={'j':'idx'}).set_index(['name','idx'])
for k in ['a','e','m16','m50','m84']:f.loc[u.index,k]=u[k if k.startswith('m') else k+'50']
t=t.join(f[['a','e','m16','m50','m84']],on=['name','idx']).join(s.M,on='name')
md.load();observations.__globals__.update({k:v for k,v in vars(md).items() if k!='observations'})
for i,v in t[t.m50.isna()].iterrows():
    x=observations(v['name']);assert len(x.planets)==1
    t.loc[i,['a','e','m16','m50','m84']]=[v.axis,v.emin,*np.quantile(fit.draw(x,8702)[0],[.16,.5,.84])]
t['ratio']=j(t.m50,t.a,t.e,t.M)/JS
t.to_csv(root/'fits.csv',index=False)
def code(n,q,e,proxy):
    return np.where(n==0,0,1+2*(q>1)+(e>.0565)+4*(n==2)*(1+(proxy>30).astype(int)))
def observed(hit='hit',mass='m50',emin=False):
    v=t[(t[hit]>0)&(t[mass]>=.25)&(t[mass]<13)&(t.a>=1)&(t.a<12)].copy()
    if emin:v.e=v.emin
    v['q']=j(v[mass],v.a,v.e,v.M)/JS
    b=v.groupby('name').agg(n=('idx','size'),q=('q','sum'),e=('e','max'),proxy=('proxy','mean')).reindex(names)
    return code(b.n.fillna(0),b.q,b.e,b.proxy)
def response(rec='rec',power=0,split=None):
    v=d[rec].values
    a=v%2;b=v//2
    y=code(a+b,a*d.j0+b*d.j1,np.maximum(a*d.e0,b*d.e1),d.proxy)
    w=(d.m0.clip(lower=.25)*np.where(d.m1>0,d.m1,1))**power
    if split!=None:w=w*(np.arange(len(d))%2==split)
    index=np.arange(len(d))//128*13+y
    A=np.bincount(index,weights=w,minlength=len(names)*18*13).reshape(len(names),18,13)[:,:17]
    A/=A.sum(2,keepdims=True)
    # shrink within each true cell by equivalent of two pooled draws
    n=128 if split is None else 64
    return (n*A+2*A.mean(0))/(n+2)
A=response()
B=d[d.cell==17]
print('JS',JS,'class',np.bincount(observed()),'null',d[d.cell==0].trigger.mean(),'JS rec',B.rec.value_counts(),'proxy',B[B.rec==3].proxy.describe())
print(t[t.hit>0][['name','ratio','e','m50','proxy']].round(3))
print(A.mean(0).round(3))
for h in [0,1,2]:
 z=d[d.cell.between(5+4*h,8+4*h)]
 print('pair',h,(z.rec==3).mean(),(z[z.rec==3].proxy<=30).mean())
np.savez_compressed(root/'joint.npz',names=names.astype(str),A=A,strict=response('tight'),light=response(power=-.5),heavy=response(power=.5),even=response(split=0),odd=response(split=1),y=observed(),yt=observed('tight'),lo=observed(mass='m16'),hi=observed(mass='m84'),fixed=observed(emin=True))
pd.DataFrame(A.mean(0)).to_csv(root/'average_response.csv')
