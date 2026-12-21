from blind import *
from scipy.optimize import least_squares
from scipy.ndimage import binary_dilation
def vel(i,u0):
 y=a['flux'][i].astype(float);var=a['var'][i].astype(float)
 valid=(y>0)&(y<1800)&np.isfinite(y+var)&(var>0)&(np.abs(y-median_filter(y,5))<460)
 p=np.arange(len(y));y=np.interp(p,p[valid],y[valid]);yh=smooth(y,1)-smooth(y,12)
 fit=[]
 for center in np.arange(180,2000,115):
  sl=np.arange(center-77,center+77);sl=sl[valid[sl]]
  if len(sl)<118 or yh[sl].std()<35:continue
  v,r=ccf(u0[sl],yh[sl],mh,np.arange(-105,106,2.))
  fit.append((center,v,r))
 fit=np.asarray(fit);keep=(fit[:,2]>.62)
 if keep.sum()<6:return None
 x=fit[keep,0].astype(int);v=fit[keep,1];train=np.arange(len(v))%2==0
 test=np.polyval(np.polyfit(x[train],v[train],2),x[~train])-v[~train]
 cf=np.polyfit(x,v,3);u=u0-np.polyval(cf,p)
 delta=np.polyval(cf,x)-v
 q=np.quantile(abs(test),.9)
 rs=[]
 for sd in np.arange(1,9,.5):
  ph=np.interp(u,grid,smooth(m,sd));rel=smooth(ph,1)-smooth(ph,12)
  rs.append(np.median([np.corrcoef(rel[c-54:c+54],yh[c-54:c+54])[0,1] for c in x]))
 best=np.arange(1,9,.5)[np.argmax(rs)]
 info=[i+1,min(x)-56,max(x)+56,len(v),np.median(fit[keep,2]),np.std(delta),q,best,max(rs),4100*np.exp(u[min(x)-56]/C),4100*np.exp(u[max(x)+56]/C)]
 return u,valid&(p>=min(x)-56)&(p<=max(x)+56),info
def main():
 # derive centres without using the arc-based order labels
 centers=[]
 for i in range(16):
  q=find(i);centers.append(q[2]);print('coarse',i+1,round(q[0],2),round(q[3],2),q[2],flush=True)
 centers=np.array(centers);co=np.polyfit(np.arange(2,16),centers[2:],3)
 p=np.arange(2028);rows=[];us=[];ms=[]
 for i in range(16):
  k=p-1200;u0=np.polyval(co,i)+k*2.636-0.00007*k*k
  t=vel(i,u0)
  if t is None:
   us.append(u0);ms.append(np.zeros(len(p),bool));continue
  u,valid,info=t;rows.append(info);us.append(u);ms.append(valid)
 df=pd.DataFrame(rows,columns='order pixel_min pixel_max n_windows median_r fit_sd heldout_p90 extra_sigma peak_r min_A max_A'.split())
 print(df.round(2).to_string(index=False));df.to_csv('registration.csv',index=False);np.savez('hires.npz',u=us,ok=ms,flux=a['flux'],var=a['var'],time=a['time'])
if __name__=='__main__':main()
