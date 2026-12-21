import os,sys
from pathlib import Path
import numpy as np,pandas as pd,emcee
from scipy.special import expit
here=Path(__file__).resolve().parent
src=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/g34data').resolve()
anc=Path(sys.argv[2] if len(sys.argv)>2 else '/tmp/g34bright').resolve()
os.chdir(src);ns={};exec(Path('analysis.py').read_text().split('def run(')[0],ns);globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
s=Path(anc/'bright_fit.py').read_text().split("code=Path")[0].replace("wd=Path(sys.argv[1])","wd=anc");exec(s)
cal,_,_=calibration(stars[stars.sep_deg<3],.03,.075,0)
dy=np.hypot(dy,.0153736981859641)
dt=(ta-2457936.875)/365.25;X=np.array([sa,ca,sa*dt,ca*dt]).T
def rvshape(time,P,e,o,l):
 M=2*np.pi*time/P+l-o;E=M.copy()
 for _ in range(4):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 u=np.cos(E)-e;b=np.sqrt(1-e**2)*np.sin(E)
 return u*np.cos(o)-b*np.sin(o),u*np.sin(o)+b*np.cos(o),1-e*np.cos(E)
def geometry(P,K,e,i,R,lg):
 a=K*P*86400/(2*np.pi*149597870.7)*np.sqrt(1-e**2)/np.sin(i)
 h=a**3/((P/365.25)**2*(10**lg/27420*R**2));B=.65*np.ones_like(h)
 for _ in range(6):B-=(B**3+h*B-h)/(3*B**2+h)
 return a,B
lo=np.array([830,18,.002,-1.48,.5,.8,4,.35,.002,.01,4500,5,2.1,.05,-.35,0,5500])
hi=np.array([940,27,.18,4.8,2.5,2.3,5.6,1,.8,6,5250,25,3,.9,.35,.6,7500])
def likelihood(a):
 good=((a>lo)&(a<hi)).all(axis=1);lp=np.full(len(a),-np.inf)
 if not good.any():return lp
 P,K,e,o,l,i,N,pi,aj,rj,T,R,lg,E,z,f,T2=a[good].T
 A,B=geometry(P,K,e,i,R,lg)
 U,V,den=rvshape(tall,*[p[:,None] for p in [P,e,o,l]])
 sh=(sa*np.sin(N[:,None])+ca*np.cos(N[:,None]))*U[:,:len(y)]+(sa*np.cos(N[:,None])-ca*np.sin(N[:,None]))*np.cos(i[:,None])*V[:,:len(y)]
 aa=y-(pi+z)[:,None]*pf-(pi*A*(1-f/(1+f)/B))[:,None]*sh
 ww=1/(dy**2+aj[:,None]**2);wx=X.T[None,:,:]*ww[:,None,:];q=wx@X
 ab=np.linalg.solve(q,(wx@aa[:,:,None]))
 r=aa-(X@ab)[:,:,0]
 chi=(ww*r*r-np.log(ww)).sum(axis=1)+np.linalg.slogdet(q)[1]
 rr=vr-K[:,None]*(U[:,len(y):]/den[:,len(y):]+(e*np.cos(o))[:,None]);ww=1/(dv**2+rj[:,None]**2)
 for j in np.unique(inst):
  jj=inst==j;w=ww[:,jj];v=rr[:,jj];sw=w.sum(axis=1);d=v-(w*v).sum(axis=1)[:,None]/sw[:,None]
  chi+=(w*d*d-np.log(w)).sum(axis=1)+np.log(sw)
 pri=primary(np.column_stack([T,E]))*(R*pi*2.25461e-11)[:,None]**2;sec=secondary(np.column_stack([T2,E]));ft=pri+f[:,None]*pri[:,:1]*sec/sec[:,:1]
 chi+=(((mobs+2.5*np.log10(ft))/sig)[:,:6]**2).sum(axis=1)+((T-4880)/120)**2+((lg-2.54)/.14)**2+cal(z)
 lp[good]=-.5*chi;return lp
if __name__=='__main__':
 center=np.array([879.3,22.83,.055,1.66,1.4216,1.392,4.766,.716,.035,.25,4873,10,2.54,.482,-.0925,.1715,6250])
 scales=[1,.2,.006,.12,.005,.015,.01,.012,.008,.08,25,.18,.03,.01,.01,.018,250]
 for j in range(4):
  np.random.seed(3341+j);x=center+np.random.randn(48,17)*scales
  sm=emcee.EnsembleSampler(48,17,likelihood,vectorize=True,moves=[(emcee.moves.DEMove(),.8),(emcee.moves.StretchMove(),.2)])
  sm.run_mcmc(x,2200)
  chain=sm.get_chain(discard=800,thin=8);np.save(here/f'chain{j}.npy',chain)
  print(j,sm.acceptance_fraction.mean(),np.median(chain[:,:,:],axis=(0,1)),flush=True)
