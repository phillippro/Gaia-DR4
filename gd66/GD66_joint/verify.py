exec(open('joint.py').read().split('def prep')[0])
z=np.load('raw10.npz');P=z['p'];A=z['a'];ph=z['phi']
L=z['logt'][:,0];RR=np.load('red3.0.npy')
for nci in [16,32,64]:
 ci,cw=np.polynomial.legendre.leggauss(nci);om=np.arange(nci*3)*2*np.pi/(3*nci)
 u,h=np.meshgrid(om,ci);U=np.cos(u.ravel());V=np.sin(u.ravel());H=h.ravel()
 scale=17.444660876/499.00478/np.sqrt(1-H**2)
 W=np.repeat(cw/2/len(om),len(om))
 out=[]
 for i0 in np.where(abs(P-5.69)<.30)[0]:
  p=P[i0];m=A*.64**(2/3)*1047.35/(499.00478*p**(2/3))
  for _ in range(4):m=A*(.64+m/1047.35)**(2/3)*1047.35/(499.00478*p**(2/3))
  idx=abs(m-2.36)<.17
  amp=A[idx]
  exec('def gaia'+open('joint.py').read().split('def gaia')[1].split('out=[]')[0])
  bf=gaia(p);v0=np.exp(L[i0,idx]);out.append([v0.sum(),(bf*v0).sum(),np.sum(bf*np.exp(RR[i0,idx])),bf.size])
 a0,b0,c1,d1=np.sum(out,axis=0);print(nci,b0/a0,c1/d1,flush=True)
