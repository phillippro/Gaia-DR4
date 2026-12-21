from base import *
c=np.vstack([np.load(a).reshape(-1,17) for a in sorted(root.glob('chain*.npy'))])
P,K,e,o,l,i,node,pi,aj,rj,T,R,lg,E,z,f,T2=c.T
m1=10**lg/27420*R**2; a1=K*P*86400/(2*np.pi*149597870.7)*np.sqrt(1-e**2)/np.sin(i); fm=(a1*np.sin(i))**3/(P/365.25)**2; h=fm/np.sin(i)**3/m1; B=getB(h);m2=m1*B/(1-B);K2=K*m1/m2
S1=primary(np.c_[T,E]); S2=secondary(np.c_[T2,E]); R2=R*np.sqrt(f*S1[:,0]/S2[:,0]); L2=R2**2*(T2/5772)**4; logg2eff=np.log10(27420*m2/R2**2)
_,_,UV=photos(T,R,T2,R2,E,pi);UV1=3631e6*(pi*2.25461e-11)**2*R**2*S1[:,-1];L1=R**2*(T/5772)**4
M=2*np.pi*(cf.bjd.to_numpy()[:,None]-2457400)/P+l-o
EE=M.copy()
for _ in range(5): EE-=(EE-e*np.sin(EE)-M)/(1-e*np.cos(EE))
pred=K*((np.cos(EE)-e)*np.cos(o)-np.sqrt(1-e**2)*np.sin(EE)*np.sin(o))/(1-e*np.cos(EE))+K*e*np.cos(o)
rr=cf.rv.to_numpy()[:,None]-pred
def wt(j):
 ww=(cf.formal**2+j**2).to_numpy()**-1;dd=rr-np.average(rr,axis=0,weights=ww)
 return np.exp(-.5*(dd**2*ww[:,None]).sum(axis=0))
def q(x,w):
 ix=np.argsort(x);return np.interp([.16,.5,.84],np.cumsum(w[ix])/w.sum(),x[ix])
W=wt(.2); wu=W*np.exp(-.5*((UV-14.12)/2.38)**2)
alpha=pi*a1*(1-f/(1+f)/B);dv1=-pred[0]/B;dv2=-pred[-1]/B; dRV=pred[-1]-pred[0]
data=pd.DataFrame({k:globals()[k] for k in ['P','K','e','i','pi','T','R','lg','E','z','f','T2','R2','L2','m1','m2','B','K2','a1','fm','alpha','L1','UV','UV1','logg2eff','dv1','dv2','dRV','W','wu']})
data.to_csv('derived.csv',index=False)
output=[]
for label,w in [('old',np.ones_like(W)),('cf',W),('cfuv',wu),('cf1',wt(.1)),('cf5',wt(.5))]:
 print(label,w.sum()**2/(w@w),'UVhi',np.average(UV>18.04,weights=w),'2ms tiny',np.average(m1<m2/2,weights=w))
 for k in data.columns[:-2]: output.append([label,k,*q(data[k].values,w)])
s=pd.DataFrame(output,columns=['fit','key','lo','median','hi']);s.to_csv('weighted.csv',index=False);print(s.query('fit=="cf" or (fit=="cfuv" and key in ["T2","R2","m2","f","L2","UV"])').round(5).to_string(index=False))
