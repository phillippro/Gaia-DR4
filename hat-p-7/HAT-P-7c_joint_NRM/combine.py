from data import *
mode=os.getenv('MODE','base')
z=np.loadtxt('digit.csv',delimiter=',')
match=abs(z[:,3])<.01
offset=np.median(z[match,4])
new=z[z[:,0]>2456500]
if mode=='old':new=new[:0]
if mode=='pre':new=new[:-4]
if mode=='four':new=new[-4:]
if mode=='drop':new=new[:-1]
if mode=='replace':
 use=j!=2
 tr,rv,sr,h,j=[v[use] for v in (tr,rv,sr,h,j)]
 new=z[abs(z[:,5])>.09]
rerr=np.hypot(sr,np.array([5,10,9,40])[j])
tr=np.r_[tr,(new[:,0]-ref)/365.25];rv=np.r_[rv,new[:,1]-offset]
h=np.r_[h,-np.sin(2*np.pi*new[:,5]/P)];j=np.r_[j,np.full(len(new),2)]
rerr=np.r_[rerr,np.hypot(new[:,2],12 if mode=='wide' else 4)]
R=np.c_[np.eye(4)[j],h]
if mode=='floor':sg=np.hypot(sg,.03*np.sqrt(np.bincount(idg)[idg]))
if mode=='quad':pass
else:B=B[:,:2]
if mode=='noGaia':sg=sg*1e5
if mode=='noTTV':s=s*1e5
