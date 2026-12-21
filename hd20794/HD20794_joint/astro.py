from prep import *
from rv import orbit
from scipy.special import logsumexp
from scipy.stats import qmc
tg=D[:,2]
tt=np.r_[tg,np.linspace(dt-1.55,dt+1.55,41)]
th=tt[len(tg):]-dt
def setup(floor=.19,hp=.6):
 F=1/(1+k*tg)
 X=D[:,3:].copy()
 X[:,2:5]*=F[:,None]
 Y=D[:,0]+(D[:,5:7]@pm+D[:,7]*165.62127)*(1-F)
 X=np.vstack([X,[[1,0,dt,0,0,0],[0,1,0,dt,0,0],[0,0,1,0,0,0],[0,0,0,1,0,0]]])
 Y=np.r_[Y,pos,vel]
 err=np.r_[np.hypot(D[:,1],floor),hp,hp,hp*.85,hp*.85]
 for j in range(4):
  W=np.diag(1/err)
  W-=(W@X)@np.linalg.pinv(W@X)@W
  r=W@Y
  if j<3:err[:len(tg)]*=np.maximum(1,abs(r[:len(tg)])/3)
 print('AL chi2',r@r,'max',max(abs(r)))
 return W,r
def project(east,north):
 a=east[:,:len(tg)]*D[:,3]+north[:,:len(tg)]*D[:,4]
 b=east[:,len(tg):];c=north[:,len(tg):]
 return np.c_[a,b.mean(1),c.mean(1),b@th/(th@th),c@th/(th@th)]
def quant(x,w):
 i=np.argsort(x)
 return np.interp([.05,.16,.5,.84,.95],np.cumsum(w[i])/w.sum(),x[i])
def joint(red,floor,hp):
 W,r=setup(floor,hp)
 rng=np.random.default_rng(432)
 S=np.load('RV'+str(red)+'.npy')
 K,P,e,w,m=S[rng.integers(len(S),size=800)].T
 ms=K*np.sqrt(1-e*e)*(.79)**(2/3)*(P/365.25)**(1/3)/.08946
 alpha=K*P*86400*np.sqrt(1-e*e)/2/np.pi/149597870700*165.62127
 a,b,_=orbit(57500+(tt+2017.5-2000)*365.25+51545-57500,*[v[:,None] for v in [P,e,w,m]])
 B=np.stack([project(a,a*0),project(a*0,a),project(b,b*0),project(b*0,b)],1)@W.T
 G=B@B.transpose(0,2,1);v=B@r
 U=qmc.Sobol(2,seed=540).random_base2(10)
 def weights(c,sn,O):
  T=np.stack([np.sin(O),np.cos(O),c*np.cos(O),-c*np.sin(O)],1)/sn[:,None]
  l=(v@T.T)*alpha[:,None]-.5*(G.reshape(-1,16)@(T[:,:,None]*T[:,None,:]).reshape(-1,16).T)*alpha[:,None]**2
  return np.exp(l)
 ci=2*U[:,0]-1;sn=np.sqrt(1-ci**2);O=2*np.pi*U[:,1]
 L=weights(ci,sn,O)
 def report(L):
  print('P K e ms mass i',*[np.round(quant(np.broadcast_to(q,L.shape).ravel(),L.ravel()),3) for q in [P[:,None],K[:,None],e[:,None],ms[:,None],ms[:,None]/sn,np.degrees(np.arcsin(sn))]])
 print(red,floor,hp)
 report(L);report(np.ones_like(L))
 ang=np.array([.5,1,2,3,5,10,20,30,60,90])
 ii=np.deg2rad(np.repeat(ang,64))
 ls=weights(np.cos(ii)*np.tile([1,-1],len(ii)//2),np.sin(ii),np.tile(np.repeat(np.arange(32)*np.pi/16,2),len(ang))).reshape(len(P),len(ang),64).mean((0,2))
 print('relative likelihood',ang,np.round(ls/ls[-1],4))
 np.savetxt('incl'+str(red)+'_'+str(hp)+'.csv',np.c_[ang,ls/ls[-1]],delimiter=',',header='folded_i_deg,likelihood_relative_to_edge_on')
if __name__=='__main__':
 for a0 in [(.22,.19,.6),(.22,.27,1.2),(0,.19,.6),(.45,.19,.6)]:joint(*a0)
