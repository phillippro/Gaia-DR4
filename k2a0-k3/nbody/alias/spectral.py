from scan import *
from scipy.optimize import minimize_scalar
from scipy.stats import spearmanr
from itertools import permutations
os.chdir('../follow');sys.path.insert(0,os.getcwd())
from tod import data,vis
xx,Y,TPL=data();os.chdir(here)
def unit(t):
 t=t-t.mean(axis=-1,keepdims=True);return t/np.linalg.norm(t,axis=-1,keepdims=True)
v=np.arange(-40,40.01,.1)
A=unit(TPL[0](xx-v[:,None]))
def profile(z):
 c=A@unit(z);ii=c.argmax();d=c[ii-1:ii+2];pk=v[ii]+.05*(d[0]-d[2])/(d[0]-2*d[1]+d[2])
 def edges(h):
  w=(c-c.min())/(c.max()-c.min());return np.interp(h,w[:ii+1],v[:ii+1]),np.interp(h,w[ii:][::-1],v[ii:][::-1])
 l,r=edges(.5)
 bis=np.array([np.mean(edges(h)) for h in [.35,.45,.55,.75,.85,.95]])
 return pk,r-l,bis[:3].mean()-bis[3:].mean(),c.max()
P=np.array([profile(y) for y in Y])
blue=np.array([profile(y)[0] for y in Y])
def subrv(idx):
 a=unit(TPL[0](xx[idx]-v[:,None]));return v[np.argmax(unit(Y[:,idx])@a.T,axis=1)]
chrom=subrv(xx<xx.mean())-subrv(xx>xx.mean())
out=pd.DataFrame(P,columns=['peak','width','BIS','corr']);out['mjd']=vis.mjd;out['chrom']=chrom
# transfer function from empirical DR17 templates
rows=[]
for s in [4,6,7,8]:
 for j in range(3):
  d=np.load('s22_%d.npz'%j);vel=d['s'][-4:,:,2][[1,2,0,3]];vel=vel-vel[:,:1];w=d['f']
  for scale in [0,.25,.5,1.]:
   for m,u in enumerate(vel):
    mix=TPL[0](xx)+scale*(w[1:,None]*TPL[s](xx-u[1:,None])).sum(0)/w[0]
    rows.append([s,j,scale,int(vis.mjd[m]),*profile(mix)])
pd.DataFrame(rows,columns=['template','chain','scale','mjd','bias','width','BIS','corr']).to_csv('blend.csv',index=False)
for j in range(3):
 d=np.load('s22_%d.npz'%j)
 out['res%d'%j]=(d['r']*d['e'])[-4:][[1,2,0,3]]
out.to_csv('lines.csv',index=False);print(out.to_string(index=False))
for k in ['BIS','width','chrom']:
 a=out[k].values;r=out.res0
 print(k,spearmanr(a,r).statistic,spearmanr(a,r).pvalue)
b=pd.read_csv('blend.csv');print(b.query('scale==1').groupby('mjd').bias.agg(['median','min','max']))
print('shape scatter')
for l,g in b.groupby('scale'):
 print(l,np.median(g.groupby(['chain','template']).bias.std()),np.median(g.groupby(['chain','template']).BIS.std()))
# Gaussian CCF sensitivity model for Gaia velocities, not Gaia spectra
rows=[]
for j in range(3):
 d=np.load('s22_%d.npz'%j);vel=d['s'][n:-4,:,2];vel=vel-vel[:,:1];e=d['e'];r=d['r'];Q=la.orth(d['W'],rcond=1e-9);g=d['g']
 U=fit(Q,mat(1/p)/e[:,None])
 for sig in [10.,14.,18.]:
  for scale in [0,.5,1.]:
   w=g.copy();w[1:]*=scale
   c=np.zeros(len(vel))
   for _ in range(30):
    a=w*np.exp(-.5*((vel-c[:,None])/sig)**2);c=(a*vel).sum(1)/a.sum(1)
   bias=np.r_[np.zeros(n),c,np.zeros(4)]/e
   rows.append([j,sig,scale,c.std(),*np.sum((U.transpose(0,2,1)@(r-bias))**2,1),*np.sum((U.transpose(0,2,1)@bias)**2,1)])
df=pd.DataFrame(rows,columns=['chain','sig','scale','rms']+list(map(str,p))+['bias'+str(z) for z in p]);df.to_csv('ccf.csv',index=False)
print(df.query('chain==0').round(3).to_string(index=False))
