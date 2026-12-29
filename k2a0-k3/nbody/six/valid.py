from model import *
import glob,json
def validate():
 d=json.load(open('inputs.json'))
 assert all(np.allclose(D[k],v) for k,v in d.items())
 for f in sorted(glob.glob('chain*.npy')):
  k,j=map(int,f[5:-4].split('_'));M=Model(k)
  if j>3:M.h=.09
  a=np.load(f);assert len(a)==(10000 if k==3 else 6000)
  for r in a[-2500::1250]:assert abs(M.score(r[:-1].copy())-r[-1])<1e-5
 print('verified',len(glob.glob('chain*.npy')))
if __name__=='__main__':validate()
