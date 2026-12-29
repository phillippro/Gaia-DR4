from test41 import *
def go():
 r,Q=isolate(y)
 grid=np.linspace(39,44,251)
 rows=[(P,*component(r,Q,P)) for P in grid];np.savetxt('observed.csv',rows,delimiter=',',header='P,amp,power',comments='')
 out=[]
 for k in [3,22,31]:
  draw=pd.read_csv('stability.csv')
  for row in draw[draw.model==k].itertuples():
   a=np.load(f'run{k}_{row.chain}.npy' if k==31 else f'better{k}_{row.chain}.npy',mmap_mode='r')
   q=decode(a[row.step,:-1]);b,_,_,rr,r1,r2,ll=calc(q,k,detail=True)
   z=best41(rr/err,Q)
   share=(q[4]+q[21])/(1+q[3]+q[4]+q[21]) if k==22 else np.nan
   out.append([k,row.chain,row.step,row.state,*z,rr.std()*1000,share,q[20]*1047.35 if k!=3 else np.nan,q[22] if k!=3 else np.nan,q[23] if k!=3 else np.nan])
 df=pd.DataFrame(out,columns='model chain step state P amp power rms shareCD mD_MJ Px ex'.split())
 df.to_csv('stable_modes.csv',index=False)
 print(df.groupby(['model','state']).median().to_string())
 print(df[(df.model==22)&(df.state=='pass')].quantile([.16,.5,.84],numeric_only=True).T)
if __name__=='__main__':go()
