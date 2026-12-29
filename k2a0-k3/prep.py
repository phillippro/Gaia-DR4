from search import *
sid=1310908754150989824
t,a,y,s,p=load(glob.glob('fits/'+str(sid)+'_*')[0],sid)
d=pd.read_csv('rv.csv');assert (d.source_id==sid).all()
d=d[d.rv_validity_flag]
np.savetxt('al.dat',np.c_[t,a,y,s,p]);np.savetxt('rv.dat',np.c_[d.obs_time_rv-2739.375,d.radial_velocity,d.radial_velocity_error])
print(len(t),np.percentile(s,[0,50,100]),len(d))
