from infer import *
def local(mode,seed):
 a=np.load('run%d_1.npy'%mode)
 x=a[np.argmax(a[:,-1]),:-1]
 return x
if __name__=='__main__':
 import infer
 mode,seed=map(int,sys.argv[1:])
 if mode==31:
  import inspect
  src=inspect.getsource(walk);src=src[:src.index(' if mode==31:')]+''' if mode==31:
  x=local(mode,seed)
  x[25]+=rng.normal(0,.006)
  if score(x,mode)<100:x=local(mode,seed)
'''+src[src.index(' C=covariance'):]
  exec(src)
 walk(mode,seed,False,10000)
