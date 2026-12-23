"""Check a practical twelve-night compromise between clustered endpoints and regular coverage."""
from simulate import *
from posterior import quant
from scipy.special import ndtr
def main():
 u=np.array([0,7,15,70,137,138,166,236,305,320,328,335])
 banks['hybrid']=u
 designs=[('deep','hybrid',12,s,3,r,b,512,12000,209) for s,r,b in [(1,0,0),(3,0,0),(5,0,0),(10,0,0),(3,4,3)]]
 execute(designs,'hybrid.csv',3)
 times1=times[u]
 rows=[];rates=[]
 for k in names:
  a=sample('deep',k);w=weight(a)
  b=np.load('cache/deep_'+k+'.npy',mmap_mode='r')
  v=b[:,:,u].sum(axis=1,dtype=float)
  v-=v[:,[0]]
  for j,i in enumerate(u):
   z=quant(v[:,j],w)
   rows.append(dict(model=k,night=i,**NIGHTS.iloc[i].to_dict(),rv16=z[0],rv50=z[1],rv84=z[2]))
  for _,_,_,s,jit,red,season,*_ in designs:
   A=transform(times1,s,jit,red,season)
   x=(times1-2028.)@A;x=x/np.linalg.norm(x)
   y=(v@A)@x
   pr=ndtr(-3-y)+ndtr(-3+y)
   rates.append(dict(model=k,instr=s,jitter=jit,red=red,season=season,trend=w@pr))
 pd.DataFrame(rows).to_csv('tables/hybrid_dates.csv',index=False)
 pd.DataFrame(rates).to_csv('tables/hybrid_trend.csv',index=False)
 print(pd.DataFrame(rates))
if __name__=='__main__':main()
