from fetchwd import *
import numpy as np
def test(field,name,ra,dec,time):
 f=pd.read_csv(field,dtype={'source_id':str})
 f['dist']=np.hypot((f.ra-ra)*np.cos(np.deg2rad(dec)),f.dec-dec)
 batch(f[f.dist>.001].nsmallest(10,'dist').source_id.tolist(),name,10)
 a=pd.read_csv(name+'0.csv',dtype={'source_id':str})
 a['dt']=(a.g_obs_time-time)*86400
 a['loss']=1-a.g_flux/a.groupby('source_id').g_flux.transform('median')
 k=a[abs(a.dt)<120];print(k[['source_id','dt','loss']]);k.to_csv(name+'stats.csv',index=False)
if __name__=='__main__':test('field','local',137.14241,17.36209,2360.252806671439)
