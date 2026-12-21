from cp import *
C=np.load('cp.npz')
ref=['KOI-'+n for n in '0044 0137 0984 3194 3663 3891'.split()]
tab=pd.concat([pd.read_csv('cal.csv'),pd.read_csv('keck.csv').query("object=='KOI-0002'")])
def rot(n):
 t=tab[tab.object==n];return (t.rotposn+t.parang-t.instangl).mean()
def model(r,pa,f=.00001):
 th=np.radians(pa);a=(tri[:,:,0]*np.cos(th)-tri[:,:,1]*np.sin(th))*r*2*np.pi/(512*9.952)
 return np.angle((1+f*np.exp(-1j*a)).prod(1))/f
def cal(n,refs=ref):
 return np.median([C[v].mean(0) for v in refs if v!=n],0)
n='KOI-1613';print(rot(n))
for r,pa in [(208.52,184.646)]:
 z=C[n].mean(0)-cal(n);grid=np.arange(0,360,.2);loss=[np.linalg.norm(z-model(r,a,.304)*.304) for a in grid];print(r,grid[np.argmin(loss)],pa-rot(n),min(loss)/np.linalg.norm(z))
n='KOI-0002';rr,pp=np.meshgrid(np.arange(50,102,2),np.arange(230,271,1))
T=np.array([model(r,p-rot(n)) for r,p in zip(rr.flat,pp.flat)])
T/=np.sum(T*T,1)[:,None]
v=C[n][np.argsort(tab[tab.object==n].ut.to_numpy())]
V=[v.mean(0)-cal(n),v[:4].mean(0)-cal(n),v[4:].mean(0)-cal(n)]+[C[j].mean(0)-cal(j) for j in ref]
F=T@np.array(V).T
idx=np.where((rr.flatten()==74)&(pp.flatten()==250))[0][0]
print('center',F[idx],F[idx,3:].std(ddof=1))
ix=np.argmax(F[:,0]);print('peak',rr.flat[ix],pp.flat[ix],F[ix],F.max(0))
pd.DataFrame(np.c_[rr.flat,pp.flat,F],columns=['rho','PA','target','early','late']+ref).to_csv('grid.csv',index=False)
