from slow import *
from multiprocessing import Pool
def again(sid):
 f=glob.glob('fits/'+str(sid)+'_*')[0]
 z=fit(f,499)
 if z['converged'] and z['conv3']:
  pd.DataFrame([z]).to_csv('res/'+str(sid)+'.result',index=False)
 print(sid,z['converged'],z['conv3'],flush=True)
if __name__=='__main__':
 d=pd.read_csv('peaks.csv')
 with Pool(4) as pool:pool.map(again,d.loc[~(d.converged&d.conv3),'source_id'].tolist(),chunksize=1)
