from sed import *
from pathlib import Path
def comp(m):
 # treat substellar components as dark in G
 f=np.where(m>=s[0,0],10**(-.4*np.interp(m,s[:,0],s[:,3])),0)
 g=-2.5*np.log10(f.sum(axis=1))
 return np.c_[g,(f[:,2:].sum(axis=1)/f.sum(axis=1))]
a=sorted(Path('init').glob('*.txt'))
m=np.array([np.loadtxt(p)[:,0] for p in a])
print('G observed',obs[1]-5*np.log10(100/28.70274))
print('range',m.min(axis=0),m.max(axis=0))
print('empirical M_G and share',np.percentile(comp(m),[16,50,84],axis=0))
print('component A brighter than .88 upper grid',sum(m[:,0]>.88))
df=pd.read_csv('draws.csv')
sub=df[df.CDG.between(.104,.153)]
print('H_C/total',sub.eval('CpairH*(1-CDH)/(1-CpairH)').quantile([.16,.50,.84]))
print('95%',df.CDG.quantile([.025,.975]))
