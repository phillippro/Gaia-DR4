from recover import *
def fast(A,k,ps=0):
 al,ac=orbit(A,A[:,5],A[:,6],A[:,7])
 return np.column_stack([np.median(base[i]+al[:,z,None]*J[ps,0,k,i]+ac[:,z,None]*J[ps,1,k,i],axis=1) for z,i in enumerate(idx)])-y
if __name__=='__main__':
 for seed in [812,123]:
  A=bank(seed,80000);B=np.vstack([truth(a) for a in np.array_split(A,40)])
  np.savez('bank%d.npz'%seed,A=A,B=B)
  print(seed,-1,limit(A,B,y[None,:]),flush=True)
  for k,ps in [(0,0),(1,0),(2,0),(0,1)]:
   U=np.vstack([fast(a,k,ps) for a in np.array_split(A,40)])
   print(seed,k,ps,limit(A,U,y[None,:]),flush=True)
