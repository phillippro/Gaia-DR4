from basevalidation import original
from epsf import *
r=np.load('controls.npz')
meta=r['meta'];counts=r['counts'];sn=r['sn']
stars=np.unique(sn);test=stars[::5];valid=np.isin(sn,test)
print('stars',len(stars),'held back',test,'total windows',len(sn))
irows={a['transit_id']:int(a['ccd_row']) for a in im}
target=np.c_[v,[irows[k] for k in ids],j,gates,[(int(k)>>15)&3 for k in ids],t,w]
for dt in [20,90,365,3000]:
 cov=[]
 for a in target[used==1]:
  b=(meta[:,1:5]==a[1:5]).all(1)&(abs(meta[:,5]-a[5])<dt/365.25)&~valid
  cov.append(b.sum())
 print('exact match',dt,sum(np.array(cov)>0),np.median(cov))
P0=np.zeros_like(u);P1=P0.copy();loss=np.zeros((2,len(u)));evals=[];templates={}
for m in [6,12]:
 sel=(used==1)&((j==1)==(m==6))
 trainmask=(~valid)&((meta[:,2]==1)==(m==6))
 valmask=valid&((meta[:,2]==1)==(m==6))
 Z=counts[trainmask,:,:m];cx=meta[trainmask,0];cy=center(Z)
 # align the across-scan profile on a subsample, keeping Gaia AL anchors
 ps=train(Z,cx,cy,m)
 templates[str(m)]=ps
 V=counts[valmask,:,:m];truth=meta[valmask,0]
 b,M=fit(V,truth,0,0,ps,0)
 err=(b[:,0]-truth)*meta[valmask,-1]
 orig,OM=original(V,truth,m);print("original: median abs, SSE vs emp SSE",np.median(abs((orig-truth)*meta[valmask,-1])),np.median(((OM-V)**2).sum((1,2))), np.median(((M-V)**2).sum((1,2))))
 print(m,len(Z),len(V),'validation signed median, median absolute, p90 abs',np.median(err),np.percentile(abs(err),[50,90]))
 evals.extend(zip(sn[valmask],meta[valmask,2],err,((M-V)**2).sum((1,2))))
 W=np.array([z for z,k in zip(windows,sel) if k]);W/=W.sum((1,2))[:,None,None]
 dh=dy[sel]/w[sel];da=(-(104.382+3.575*t[sel])*np.cos(h[sel])+(-252.513+12.179*t[sel])*np.sin(h[sel]))/(176.8*(12/m))
 for k,(q,out) in enumerate([(0,P0),(.054,P1)]):
  b,M=fit(W,v[sel],dh,da,ps,q)
  out[sel]=x0[sel]+w[sel]*b[:,0];loss[k,sel]=((M-W)**2).sum((1,2))
with open('validation.csv','w') as f:
 writer=csv.writer(f);writer.writerow(['source_id','ccd','al_error_mas','sse']);writer.writerows(evals)
np.savez('profiles.npz',**templates)
print('SSE',np.median(loss[:,used==1],axis=1),sum(loss[1]<loss[0]))
I=[r['transit_id'] for r in csv.DictReader(open('matched2D.csv'))]
a=np.genfromtxt('matched2D.csv',delimiter=',',skip_header=1)[:,1:]
Y=np.array([[np.median(y[(ids==i)&(used==1)]) for y in [P0,P1,u+P1-P0]] for i in I])
assert np.all(np.diff(a[:,0])>=0)
B=np.c_[a[:,4],a[:,7],Y]
np.savetxt('emp_centroids.csv',np.column_stack([I,a[:,:4].astype(str),B.astype(str)]),fmt='%s',delimiter=',',header='transit_id,t_years,scan_rad,pf,colour,Gaia,analytic_diff,emp_single,emp_double,emp_diff',comments='')
ps,r0,r1=solve(*a[:,:4].T,B)
np.savetxt('periods.csv',np.c_[grid,ps],delimiter=',',header='P_days,Gaia,analytic_diff,emp_single,emp_double,emp_diff',comments='')
solve(*a[:,:4].T,B,False)
