exec(open('fit.py').read().split('periods=')[0].split(' return [logsumexp')[0]+'''
 rng=np.random.default_rng(710)
 idx=rng.choice(len(ll),size=100000,p=np.exp(ll-logsumexp(ll)))
 S=np.linalg.inv(m[idx])
 ab=(S@r[idx,:,None]+np.linalg.cholesky(S)@rng.normal(size=(len(idx),2,1)))[:,:,0]
 amp=np.linalg.norm(ab,axis=1)
 inc=np.arccos(abs(i[idx]))
 mass=amp/28.4329*(P/365.25)**(1/3)*.595**(2/3)*317.83/np.sin(inc)
 return np.round(np.percentile(amp,[16,50,84]),2),np.round(np.percentile(inc*180/np.pi,[5,50]),2),np.round(np.percentile(mass,[5,50,95]),2)
''')
for P in [36.8,123,191,202,650]:
 val,q,cov,h=rv(P,True)
 for g in [False,True]:
  print(P,g,*joint(P,q[-2:],cov[-2:,-2:],g))
