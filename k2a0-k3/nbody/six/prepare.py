import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
os.chdir('../follow');sys.path.insert(0,'.')
from tod import *
import sed
X,Y,T=data()
# project nuisance vectors and compress onto predicted shifts
Q=np.linalg.qr(np.stack([np.ones(len(X)),Y.mean(0),T[0](X,1),T[0](X,2)],axis=1))[0]
def proj(a):return a-(a@Q)@Q.T
v=np.arange(-180.,181.)
V=proj(T[7](X-v[:,None]))
P=np.linalg.svd(V[140:221],full_matrices=False)[2][:12].T
Z=proj(Y)@P
Z=Z[[2,0,1,3]]
print(X.size,Z.std(0),np.linalg.norm(Z-Z.mean(0)),np.linalg.norm(V[190]-V[180]))
np.savez('../six/data.npz',spec=Z-Z.mean(0),tpl=V@P,grid=sed.s,obs=sed.obs,ext=sed.A)
