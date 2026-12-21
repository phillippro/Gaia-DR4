import numpy as np,pandas as pd,glob,os
d=pd.read_csv('epoch.raw')
def A(k):
 return np.array([np.fromstring(str(v).strip('()').replace('true','1').replace('false','0'),sep=',') if ',' in str(v) else np.full(10,v) for v in d[k]],float).ravel()
m=(A('used_by_agis_al')==1)&(np.arange(len(d)*10)%10!=0)
tg=(A('obs_time_tcb')+A('obs_time_bary_corr'))[m]/86400e9/365.25-7.5
theta=np.deg2rad(A('scan_pos_angle')[m]);east=np.sin(theta);north=np.cos(theta)
g=A('centroid_pos_al')[m];sg=np.hypot(A('centroid_pos_error_al')[m],A('agis_source_excess_noise')[m])
idg=np.repeat(np.arange(len(d)),10)[m]
G=np.c_[east,north,tg*east,tg*north,A('parallax_factor_al')[m],A('colour_factor_al')[m]]
D=np.c_[G,east*tg**2/2,north*tg**2/2,east*tg**3/6,north*tg**3/6]
def fit(X,y,s):
 a=X/s[:,None]; b=np.linalg.lstsq(a,y/s,rcond=None)[0]; res=(y-X@b)/s
 print(len(y),np.round(b,5),np.diag(np.linalg.inv(a.T@a))**.5, res@res,np.max(abs(res)))
if __name__=='__main__':
 print(tg.min(),tg.max(),len(set(idg)));fit(G,g,sg);fit(D,g,sg)
ref=2451545+17.5*365.25
T=2454954.35826;P=2.20473545
r=[];j=[]
for k,f in enumerate(sorted(glob.glob('*.dat'))):
 x,y,z=np.loadtxt(f,skiprows=1,usecols=(0,1,2)).T
 phase=(x-T+P/2)%P-P/2
 ok=(abs(phase)>.09)&((abs(x-2455401.7)>.15)|(os.getenv('KEEP')=='1'))
 r.extend(np.c_[x,y,z,-np.sin(phase*2*np.pi/P)][ok]);j.extend([k]*ok.sum())
tr,rv,sr,h=np.array(r).T;tr=(tr-ref)/365.25
R=np.c_[np.eye(4)[j],h,tr];j=np.array(j)
t,s=np.loadtxt(glob.glob('*tim1')[0],skiprows=1).T
tt=(t-ref)/365.25;dt=(t-T-P*np.rint((t-T)/P))*86400;s*=86400
B=np.c_[tt*0+1,tt,tt**2]
if __name__=='__main__':
 fit(R,rv,np.hypot(sr,np.array([4,10,7,37])[j]));fit(B,dt,s)
 for k in [0,2]:fit(R[j==k][:,[k,4,5]],rv[j==k],np.hypot(sr[j==k],5))
