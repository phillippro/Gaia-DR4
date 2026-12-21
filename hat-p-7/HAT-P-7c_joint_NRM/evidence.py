from nmodel import *
from scipy.special import gammaln,logsumexp
a=pd.read_pickle('orbits.pkl').reset_index(drop=True)
seq=[]
for line in open('dwarf'):
 s=line.split()
 if len(s)==32 and s[0].startswith(('K','M','G')):
  try:seq.append([float(s[k]) for k in [30,13,22]])
  except:pass
seq=np.array(sorted(seq))
rng=np.random.default_rng(4839);N=len(a);v=rng.normal(size=N);u=rng.normal(size=N)
def beta(j,app,off=0):
 return 10**(-.4*(np.interp(a.mass.to_numpy()/1047.35,seq[:,0],seq[:,j],left=99)+5*np.log10(100/2.975)-app+off))
def light(off=0,scatter=True):
 g=beta(1,10.367682,off+.4*v*scatter);k=beta(2,9.334,off+.3*(.8*v+.6*u)*scatter)
 return -g*a.cross.values-.5*g*g*a.norm.values,k/(1-k),g
ga,f,b=light();a['gfrac']=b;a['flux']=f;a['scale']=1-b*(a.star*1047.35+a.mass)/a.mass
a['rho']=np.hypot(a.east,a.north);a['pa']=(np.degrees(np.arctan2(a.east,a.north))-60)%360+60
a['old']=np.hypot(a.east-84*np.sin(np.radians(238)),a.north-84*np.cos(np.radians(238)))<5
a['bd']=a.mass<80;a['retro']=a.inc>90
spec={'physical':{},'gaussian':{'df':np.inf},'sigma1.5':{'scale':1.5},'sigma0.8':{'scale':.8},'isotropic':{'sh':1},'sh25':{'sh':.25},'taper55':{'idx':1},'taper95':{'idx':2}}
for k in refs:spec['omit'+k]={'drop':k};spec['control'+k]={'tar':k}
def prepare(df=6,scale=1,**kw):
 z,W=setup(**kw);W/=scale**2;q0=z@W@z;logdet=np.linalg.slogdet(W)[1]/2
 if np.isinf(df):l0=logdet-14*np.log(2*np.pi)-q0/2
 else:l0=logdet+gammaln((df+28)/2)-gammaln(df/2)-14*np.log(df*np.pi)-(df+28)/2*np.log1p(q0/df)
 return z,W,df,q0,l0
def ll(h,conf):
 z,W,df,q0,l0=conf
 r=z-h;dq=(r@W*r).sum(1)-q0
 return -.5*dq if np.isinf(df) else -.5*(df+28)*np.log1p(dq/(q0+df))
cfg={k:prepare(**s) for k,s in spec.items()}
other={k:light(x,s) for k,x,s in [('bright',-.4,True),('faint',.4,True),('fixed',0,False)]}
out=[]
for i in range(0,N,1500):
 sl=slice(i,i+1500);E=phase(a.east.values[sl],a.north.values[sl]);h=model(E,f[sl])
 vals={k:ll(h,c) for k,c in cfg.items()}
 for k,(_,ff,_) in other.items():vals[k]=ll(model(E,ff[sl]),cfg['physical'])
 vals['free']=ll(model(E,np.exp(rng.uniform(np.log(.0003),np.log(.06),len(E)))),cfg['physical'])
 out.append(pd.DataFrame(vals))
L=pd.concat(out,ignore_index=True)
def quant(x,w):
 ix=np.argsort(x);return np.interp([.025,.16,.5,.84,.975],np.cumsum(w[ix]),x[ix])
rows=[];qq=[];samp=[]
for name,sel in [('RV',a['sample']!='KPF'),('KPF',a['sample']=='KPF')]+[(k,a['sample']==k) for k in ['base1','base2','base13']]:
 ids=np.where(sel)[0];tab=a.iloc[ids];lw=np.log(tab.wt.values);lw-=logsumexp(lw)
 for k in ['dark','photo']+list(L):
  if name.startswith('base') and k not in ['dark','photo','physical']:continue
  G=np.zeros(N) if k=='dark' else other[k][0] if k in other else ga
  gw=lw+G[ids];gz=logsumexp(gw);l=gw+(L[k].values[ids] if k in L else 0)
  logB=logsumexp(l)-gz;w=np.exp(l-logsumexp(l));l0=cfg.get(k,cfg['physical'])[-1]
  r=dict(sample=name,model=k,logZphoto_dark=gz,lnZ0_NRM=l0,lnZ1_NRM=l0+logB,lnBF=logB,BF=np.exp(logB),ESS=1/sum(w*w),maxw=w.max(),p80=w@tab.bd.values,pgt90=w@tab.retro.values,pold=w@tab.old.values)
  if k in ['dark','photo','physical','free']:
   for col in 'mass inc period ecc sma msini rho pa scale flux gfrac'.split():
    qs=quant(tab[col].values,w);qq.append([name,k,col,*qs])
   if name in ['RV','KPF'] and k=='physical':
    temp=tab.copy();temp['weight']=w;temp['log_nrm_lr']=L[k].values[ids];temp['log_gaia_lr']=G[ids];samp.append(temp)
  rows.append(r)
pd.DataFrame(rows).to_csv('evidence.csv',index=False)
pd.DataFrame(qq,columns='sample model field q025 q16 q50 q84 q975'.split()).to_csv('stats.csv',index=False)
pd.concat(samp).to_csv('weighted.csv.gz',index=False,float_format='%.10g')
