import numpy as np,csv
from scipy.stats import f
D=[]
for r in csv.DictReader(open('EPOCH_ASTROMETRY')):
 m=np.array(r['used_by_agis_al'][1:-1].split(', '))=='true'
 if not m.any():continue
 def get(k):return np.array(r[k][1:-1].split(','),float)[m]
 a,y,e,t=map(get,['scan_pos_angle','centroid_pos_al','centroid_pos_error_al','obs_time_tcb'])
 D.append([*np.average([a,y,t],axis=1,weights=e**-2),float(r['parallax_factor_al']),len(a),float(r['obs_time_bary_corr'])])
a,y,t,p,n,c=np.array(D).T;t=(t+c)/8.64e13
s=np.sin(np.deg2rad(a));b=np.cos(np.deg2rad(a));u=t/365.25-7
X=np.array([s,b,u*s,u*b,p]).T
fit=lambda x,y:np.linalg.lstsq(x,y,rcond=None)[0]
print(len(y),n.sum(),np.ptp(t),fit(X,y))
y=(y-X@fit(X,y))*1000
print(np.std(y),max(abs(y)),np.round(np.sort(y)[[0,1,-2,-1]],2))
from scipy.optimize import minimize
from scipy.linalg import solve_triangular
from scipy.special import logsumexp
import glob
names=['PFS','APF','HARPSpre','HARPSpost','SEIMEI','NEID']
R=[]
for j,name in enumerate(names):
 d=np.loadtxt(glob.glob('GJ710_'+name+'.*')[0],skiprows=1)
 d=d[d[:,0].argsort()]
 for z in np.split(d,np.where(np.diff(d[:,0])>.5)[0]+1):
  w=z[:,2]**-2
  R.append([*np.average(z[:,:2],weights=w,axis=0),w.sum()**-.5,j,len(z),np.average(z[:,4],weights=w) if j==0 else 0])
T,V,E,J,N,H=np.array(R).T
np.savetxt('nightly.csv',R,delimiter=',',header='BJD,RV_m_s,err_m_s,instrument_0to5,n_exp,PFS_Halpha',comments='')
print(len(T),N.sum(),sum((J==0)&(T<2459000)))
T-=2458700
t+=2455197.5-2458700
t-=1.55052e-8*(t+2458700-2443144.5)
G=np.eye(6)[J.astype(int)]
B=np.c_[G,T/365.25]
sep=abs(T[:,None]-T)
def rv(P,red=False,base=B):
 l=2*np.pi*T/(P or 1)
 M=np.c_[base,np.cos(l),np.sin(l)] if P else base
 def loss(h,full=False):
  C=np.diag(E**2+G@h[:6]**2)
  if red:
   for j in range(2):
    C+=h[6+j]**2*np.outer(G[:,j],G[:,j])*np.exp(-sep/np.exp(h[-1]))
  L=np.linalg.cholesky(C)
  w=solve_triangular(L,np.c_[M,V],lower=True)
  A,v=w[:,:-1],w[:,-1]
  q=fit(A,v);res=v-A@q
  score=res@res+2*np.log(np.diag(L)).sum()
  if full:return score,q,np.linalg.inv(A.T@A),h
  return score
 starts=[[2,5,2,1,1,2]+([3,2,np.log(tau)] if red else []) for tau in ([4,60] if red else [1])]
 opt=min([minimize(loss,z,bounds=[(0,40)]*6+([(0,40)]*2+[(np.log(.3),np.log(500))] if red else []),method='L-BFGS-B') for z in starts],key=lambda x:x.fun)
 return loss(opt.x,True)
def joint(P,q,cov,group=False):
 # RV = A cos L + B sin L. Tangent axes: (A cos L+B sin L, cos i (A sin L-B cos L)).
 l=2*np.pi*t/P
 Z=np.array([s*np.cos(l),s*np.sin(l),b*np.cos(l),b*np.sin(l)]).T
 C=np.eye(len(t))*32.2**2
 if group:
  g=np.cumsum(np.r_[True,np.diff(t[np.argsort(t)])>1])[np.argsort(np.argsort(t))]
  C=.6*C+.4*32.2**2*(g[:,None]==g)
 W=np.linalg.inv(np.linalg.cholesky(C))
 A=W@X;z=W@Z;v=W@y
 z-=A@fit(A,z);v-=A@fit(A,v)
 u=z.T@z;d=z.T@v
 co=np.linspace(-1,1,1001)[:-1]+.001
 om=np.arange(128)*2*np.pi/128
 i,o=np.meshgrid(co,om,indexing='ij')
 i=i.ravel();o=o.ravel()
 x=np.cos(o);h=np.sin(o)
 F=np.array([[x,h*i],[-h*i,x],[h,-x*i],[x*i,h]]).transpose(2,0,1)
 F*= (P*86400*52390/(2*np.pi*149597870700)/np.sqrt(1-i*i))[:,None,None]
 # integrate RV coefficients analytically at fixed fitted RV covariance
 Q=np.linalg.inv(cov);m=F.transpose(0,2,1)@u@F+Q
 r=F.transpose(0,2,1)@d+Q@q
 ll=.5*((r*np.linalg.solve(m,r[:,:,None])[:,:,0]).sum(1)-q@Q@q+np.linalg.slogdet(Q)[1]-np.linalg.slogdet(m)[1])
 return [logsumexp(ll)-np.log(len(ll)),2*ll.max(),np.min([100,np.exp(logsumexp(ll[np.abs(i)>np.cos(np.deg2rad(30))])-logsumexp(ll))*100])]
periods=[36.8,123,191,202,650]
out=[]
for red in [False,True]:
 null=rv(0,red)
 print('null',red,null[0],null[-1])
 for P in periods:
  val,q,cov,h=rv(P,red)
  q=q[-2:];cov=cov[-2:,-2:]
  K=np.linalg.norm(q)
  row=[int(red),P,K,np.sqrt(q@cov@q)/K,K*P*.0048155, null[0]-val-2*np.log(len(V)),*joint(P,q,cov),*joint(P,q,cov,True),*q]
  out.append(row); print(np.round(row,3),np.round(h,2),flush=True)
np.savetxt('results.csv',out,delimiter=',',header='red,P_d,K_m_s,conditional_se_K,alpha_sini_uas,BICnull_minus_BICorb_RV,log_Gaia_ratio,twice_max_log_ratio,percent_pole30,group_log_ratio,group_twice_max,group_percent_pole30,A,B',comments='')
