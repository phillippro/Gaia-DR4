exec(open('solve.py').read().split('rows=[]')[0])
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar
def orbitfit(w,y,sn,t,two,tag):
 o=list(old);bounds={0:(871,891),2:(.02,.06),4:(22.3,24.3),5:(16.5,18.5)}
 def merit(params):
  b,z=runfd(w,y,sn,t,params,two,'scratch')
  return np.sum((sn[:,None]*z)**2)
 for k,(lo,hi) in bounds.items():
  if k==5 and not two:continue
  def f(v):
   p=o.copy();p[k]=v;return merit(p)
  vals=[o[k],lo,hi,minimize_scalar(f,bounds=(lo,hi),method='bounded',options={'maxiter':8}).x]
  o[k]=min(vals,key=f)
 b,z=runfd(w,y,sn,t,o,two,tag)
 return b,z,o
fig,axes=plt.subplots(6,4,figsize=(14,11),sharex='col',sharey='col')
for i,sp in enumerate(spds):
 for j,(arm,name) in enumerate([('B','joint_ss'),('B','joint_fd'),('B','optimized_fd'),('R','joint_ss')]):
  d=np.load(f'input/{arm}{sp}.npz');w=d['wave'];t=d['t'];sn=d['snr']
  if name=='optimized_fd':
   a,z1,o1=orbitfit(w,d['y'],sn,t,False,f'B{sp}_optimized_sb1')
   m,z,o=orbitfit(w,d['y'],sn,t,True,f'B{sp}_optimized_sb2')
   np.savez(out/f'B{sp}_optimized_fd.npz',models=m,res=z,res1=z1,orbit=o,orbit1=o1)
  rec=np.load(out/f'{arm}{sp}_{name}.npz')['models'][1];ax=axes[i,j]
  ax.plot(w,(rec-gaussian_filter1d(rec,45))*.48/1.48,lw=.65,color='k')
  if arm=='B':
   ax.set_xlim(5158,5191)
   for x in [5168.76,5174.12,5185.05]:ax.axvline(x,lw=.5,color='red')
  else:
   ax.set_xlim(6550,6580);ax.axvline(6564.61,lw=.5,color='red')
  ax.set_ylim(-.12,.09);ax.grid(alpha=.2)
  if i==0:ax.set_title(arm+' '+name)
  if j==0:ax.set_ylabel(str(sp or 'control'))
fig.tight_layout();fig.savefig('profiles.png',dpi=125)
