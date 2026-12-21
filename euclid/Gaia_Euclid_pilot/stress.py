from pathlib import Path
for name in ['pilot','two']:
 s=Path(name+'.py').read_text()
 s=s.replace('d=design([P])[0]@np.c_[np.zeros((N,4)),np.full(N,pl),B].T','''# Keep projected orientation and randomize periastron epoch independently.
 mean=2*np.pi*t[:,None]/P+np.random.default_rng(123+P).uniform(0,2*np.pi,N)
 E=mean
 for _ in range(40): E=mean+.4*np.sin(E)
 d=pl*base[:,4,None]+(E*0+np.cos(E)-.4)*(x[:,None]*B[:,0]+y[:,None]*B[:,1])+np.sqrt(.84)*np.sin(E)*(x[:,None]*B[:,2]+y[:,None]*B[:,3])''').replace('simulation.csv','ecc1.csv').replace('two_epochs.csv','ecc2.csv')
 exec(s)
