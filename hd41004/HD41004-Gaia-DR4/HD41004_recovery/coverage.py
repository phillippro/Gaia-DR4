from recover import *
import sys
seed=int(sys.argv[1]);f=np.load('bank%d.npz'%seed);A=f['A'];B=f['B']
rng=np.random.default_rng(seed+6)
if sys.argv[2]=='direct':
 r0=np.load('direct.npz');a=r0['a'];Z=r0['Y'];obs=truth(a)
 approx=response(a)
 print('approx rms errors',np.percentile(np.std((Z[:,0]-approx)@Q,axis=1),[50,90,99]),flush=True)
 for k in range(4):print('direct gain',k,np.percentile(gain(obs,Z[:,k]),[5,16,50,84,95]),flush=True)
 np.savetxt('direct.csv',np.c_[a,*[gain(obs,Z[:,k]) for k in range(4)],gain(obs,approx)],delimiter=',',header='P,e,omega,phase,K,cosi,node,alpha,mass,g_proxy,g_geom,g_double,g_single,g_linear',comments='')
 Ys=Z[:,0]
else:
 a=draws(200,seed+10);obs=truth(a);Ys=np.vstack([response(b) for b in np.array_split(a,6)])
g=gain(obs,Ys)
groups=np.cumsum(np.r_[0,np.diff(T)*365.25>4])
R=Q@y;sig=np.linalg.norm(R)/np.sqrt(df)
signs=rng.choice([-1.,1.],(len(a),max(groups)+1))[:,groups]
wild=signs*R/np.sqrt(np.diag(Q))
noise=rng.normal(0,sig,size=obs.shape)
print('sigma',sig)
for tag,Y in [('white',Ys+noise),('group',Ys+wild),('ideal',obs+noise)]:
 U=limit(A,B,Y)
 np.savetxt('%s%d_%s.csv'%(sys.argv[2],seed,tag),np.c_[a,g,U],delimiter=',',header='P,e,omega,phase,K,cosi,node,alpha,mass,gain,m16,m50,m84,m95,ess,p_above_5p88',comments='')
 for m in np.unique(a[:,-1]):
  z=a[:,-1]==m;up=U[z,3]
  print(tag,m,z.sum(),'gain',round(np.median(g[z]),3),'belowTrue',sum(up<m),'below588',sum(up<=5.88),'medU',round(np.median(up),2),'ESS<30',sum(U[z,4]<30),flush=True)
