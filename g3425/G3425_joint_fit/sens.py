import analysis as m
import numpy as np
from scipy.optimize._numdiff import approx_derivative
for floor in [0,.05,.1]:
 m.dy=np.hypot(np.asarray(m.al)[:,4],floor)
 for z in [0,-.065734]:
  b=m.run(z,True,False,1); d=m.run(z,False,False,1,b.x)
  def geom(p):
   pi=p[7];a=m.orbit(p)[2];h=a**3/((p[0]/365.25)**2*(10**p[19]/27420*p[18]**2));B=np.roots([1,0,h,-h]);B=B[np.isreal(B)].real[0];r=1-p[-1]/(1+p[-1])/B
   return np.array([pi,pi*a*r,r])
  J=approx_derivative(geom,b.x);ok=b.active_mask==0;C=J[:,ok]@np.linalg.pinv(b.jac[:,ok].T@b.jac[:,ok],rcond=1e-14)@J[:,ok].T
  print('SUMMARY',floor,z,round(2*(d.cost-b.cost)-np.log(len(m.y)+len(m.vr)+8),2),geom(b.x),np.sqrt(np.diag(C)),C[1,0]/np.sqrt(C[1,1]*C[0,0]),flush=True)
