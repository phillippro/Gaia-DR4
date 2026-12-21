from recover import *
f=np.load('bank311.npz');A=f['A'];B=f['B']
d=np.load('direct.npz');e=np.load('extra.npz');use=d['a'][:,8]==5.88
a=np.vstack([d['a'][use],e['a']]);Z=np.vstack([d['Y'][use],e['Y']])
obs=truth(a)
rng=np.random.default_rng(480);groups=np.cumsum(np.r_[0,np.diff(T)*365.25>4]);R=Q@y
W=rng.normal(size=obs.shape)*np.linalg.norm(R)/np.sqrt(df)
G=rng.choice([-1,1],(len(a),max(groups)+1))[:,groups]*R/np.sqrt(np.diag(Q))
res=[a]
print('gain',np.percentile(gain(obs,Z[:,0]),[5,50,95]))
for tag,Y in [('proxy',Z[:,0]),('geom',Z[:,1]),('double',Z[:,2]),('ideal',obs)]:
 res.append(gain(obs,Y)[:,None])
 for lab,noise in [('white',W),('group',G)]:
  U=limit(A,B,Y+noise)
  res.append(U[:,[3,4]])
  print(tag,lab,'under',sum(U[:,3]<5.88),'ESS<30',sum(U[:,4]<30),'median upper',np.median(U[:,3]),flush=True)
np.savetxt('boundary.csv',np.hstack(res),delimiter=',',header='P,e,omega,phase,K,cosi,node,alpha,mass,'+','.join(t+'_'+p for t in ['proxy','geom','double','ideal'] for p in ['gain','white95','whiteESS','group95','groupESS']),comments='')
aa=np.vstack([d['a'],e['a']]);YY=np.vstack([d['Y'],e['Y']]);ref=truth(aa)
np.savetxt('all_direct.csv',np.c_[aa,*[gain(ref,YY[:,j]) for j in range(4)]],delimiter=',',header='P,e,omega,phase,K,cosi,node,alpha,mass,g_proxy,g_geom,g_double,g_single',comments='')
print('global gain',np.percentile(gain(ref,YY[:,0]),[5,50,95]))
print('approximation rms',np.percentile(np.std((YY[:,0]-response(aa))@Q,axis=1),[50,95]))
