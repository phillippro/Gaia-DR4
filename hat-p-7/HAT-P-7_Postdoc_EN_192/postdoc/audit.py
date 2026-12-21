from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import binomtest
import matplotlib.pyplot as plt
C=Path('../cascade');J=Path('../joint')
def read(d):return pd.read_csv(C/d)
D=read('draws.csv');p=read('paired.csv')
assert len(p)==64 and not p.duplicated(['k','B']).any()
s=p[p.qc>10];assert len(s)==36
marks=[]
for k in sorted(set(s.k)):
 x,y=[np.loadtxt(C/f'uniform/t{k}_{b}.csv',delimiter=',',ndmin=2) for b in [0,1]]
 n=min(len(x),len(y));x=x[:n];y=y[:n]
 v=D.loc[k];j=np.arccos(np.clip(np.cos(np.deg2rad(10))*np.cos(np.deg2rad(v.IB))+np.sin(np.deg2rad(10))*np.sin(np.deg2rad(v.IB))*np.cos(v.phi-v.nodeB),-1,1))
 marks.append([k,v.qc,np.rad2deg(j),n*200,*[z[:,5].min() for z in (x,y)],*[z[:,2].max() for z in (x,y)],*[z[:,4].max()-v.ecc for z in (x,y)],*[z[:,6].max() for z in (x,y)]])
m=pd.DataFrame(marks,columns='k qc0 I_cB_deg common_yr q0 q1 eb0 eb1 dec0 dec1 err0 err1'.split())
m.to_csv('matched.csv',index=False)
print(m.round(3).to_string(index=False))
for z in [8,9,10]:
 v=(m.q1<z).sum();print(z,v,(m.q0<z).sum(),binomtest(v,18).proportion_ci())
print('dec',sum(m.dec1>.1),'eb',sum(m.eb1>.4),'q delta',np.percentile(m.q1-m.q0,[16,50,84]))
print('pilot',pd.crosstab(read('pilot/result.csv').status,read('pilot/result.csv').B))
print(pd.crosstab(p.outcome,p.B))
figsize=(7.2,2.65);blue='#126e73';grey='#8798ab';red='#bc542d'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#193852','axes.edgecolor':grey,'legend.frameon':False})
def save(f,name):
 f.tight_layout();f.savefig(name+'.png',dpi=215);plt.close(f)
f,ax=plt.subplots(figsize=figsize);m=m.sort_values('qc0');x=np.arange(18)
ax.vlines(x,m.q1,m.q0,color='#b2c2ca');ax.scatter(x,m.q0,color=grey,label='Without B',s=24);ax.scatter(x,m.q1,color=blue,label='With B',s=22);ax.axhline(10,ls='--',color=red);ax.set(xticks=x,xticklabels=m.k,ylabel='Minimum q of c (au)',xlabel='Pair ID, ordered by initial q of c');ax.legend(loc='upper left',ncol=2);save(f,'pairs')
f,aa=plt.subplots(2,1,figsize=(7.2,3.6),sharex=True)
for B,co,label in [(0,grey,'Without B'),(1,blue,'With B')]:
 z=np.loadtxt(C/f'long/t32_{B}.csv',delimiter=',')
 for ax,col in zip(aa,[6,2]):ax.plot(z[:,0]/1000,z[:,col],color=co,lw=1.4,label=label)
for ax,k in zip(aa,['c','b']):
 ax.set(ylabel='Eccentricity '+k,xlim=(0,131));ax.axvline(92.8,c=red,ls=':');ax.axvline(112.4,c=red,ls=':')
aa[0].legend(ncol=2,loc='upper left');aa[1].set_xlabel('Time (kyr)');save(f,'case32')
f,ax=plt.subplots(figsize=figsize)
for folder,label,co in [('followB','Switch 0.15 yr',blue),('extended','Switch 0.075 yr',red),('verify','IAS15 from start',grey)]:
 z=np.loadtxt(C/f'{folder}/t20_1.csv',delimiter=',')
 ax.semilogy(z[:,0]/1000,z[:,1],label=label,c=co)
ax.set(xlim=(780,807),ylim=(.02,9),xlabel='Time (kyr)',ylabel='Planet semimajor axis (au)');ax.legend(loc='lower left');ax.axhline(.1,ls=':',c=grey);save(f,'case20')
a=pd.read_csv(J/'weighted.csv.gz');a=a[a['sample']!='KPF']
f,axes=plt.subplots(1,2,figsize=(7.2,2.48))
for w,co,n in [(a.wt*np.exp(a.log_gaia_lr),grey,'No NRM'),(a.weight,blue,'With NRM')]:
 w=w/w.sum()
 for field,ax,lim,lab in [(a.mass,axes[0],800,'Mass (Jupiter masses)'),(a.sma*(1-a.ecc),axes[1],35,'Periastron (au)')]:
  idx=np.argsort(field.values);ax.plot(field.values[idx],np.cumsum(w.values[idx]),color=co,label=n);ax.set(xlim=(0,lim),ylim=(0,1),xlabel=lab)
axes[0].legend();axes[0].set_ylabel('Cumulative probability');axes[1].axvline(10,ls=':',c=red);save(f,'post')
f,aa=plt.subplots(2,1,figsize=(7.2,3.12),sharex=True)
for folder,B,co,label in [('controls',0,grey,'Without B'),('verify1',1,blue,'With B')]:
 z=np.loadtxt(C/folder/f't1_{B}.csv',delimiter=',')
 for ax,y in zip(aa,[z[:,5]*(1-z[:,6]),z[:,1]]):ax.plot(z[:,0]/1e6,y,c=co,label=label,lw=1)
aa[0].legend(loc='upper left',ncol=2);aa[0].set_ylabel('q of c (au)');aa[1].set_ylabel('a of b (au)');aa[1].set_xlabel('Time (Myr)');aa[0].set_xlim(0,1.01);save(f,'one')
