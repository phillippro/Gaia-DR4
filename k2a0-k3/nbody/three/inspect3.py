from pull import *
from search import *
for i,s in enumerate(ids.split(',')):
 r=cat.loc[int(s)]
 t,a,y,se,p=load(glob.glob('fits/'+s+'*')[0],int(s))
 X=np.array([np.sin(a),np.cos(a),p,t*np.sin(a)/365.25,t*np.cos(a)/365.25]).T
 X=np.c_[X,orbit(t,a,r.period,r.eccentricity,r.t_periastron),orbit(t,a,r.period2,r.eccentricity2,r.t_periastron2)]
 q=np.linalg.lstsq(X,y,rcond=None)[0]
 print(i,q, np.std(y-X@q),np.median(se))
 for v in q[5:].reshape(-1,2,2):print(np.linalg.svd(v)[1])
 np.savetxt(f'al{i}',np.c_[t,a,y,se,p])
