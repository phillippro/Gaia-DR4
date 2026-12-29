from sample import *
def align(k):
 M=Model(k);x=np.load('init%d.npz'%k)['x']
 x[4]=np.log(.0025);x[M.O+18:M.O+24]=[3.896,.05,1.2,.18,.25,3.0]
 if k==33:
  x[5]=np.log(.001);x[M.O+24:]=[2.3414,.065,2,.2,-.6,2.95]
 if k==23:x[4]=np.log(.001)
 # find local mode without jumping to highly inclined region
 l=M.lo.copy();u=M.hi.copy()
 for i in M.ii[3:]:
  M.hi[i]=.35;M.hi[i-2]=.25
 x=M.optimize(x,12)
 M.lo=l;M.hi=u
 print('mode',k,M.score(x),M.evaluate(x,h=M.h*.5),M.sim(x,.2,500),flush=True)
 np.save('aligned%d'%k,x)
if __name__=='__main__':
 with Pool(3) as pool:pool.map(align,[32,33,23])
