from combine import *
bjd,berv,inner,kr,ke=np.loadtxt('night.csv',delimiter=',',skiprows=1).T
if mode=='broad':ke*=2
if mode=='tight':ke*=.5
if mode=='red':kr=np.median(np.loadtxt('alternatives.csv',delimiter=',',skiprows=1)[4:,4:],axis=0)
if mode=='pair':kr=np.array([-138.,0,13.])
if mode=='omit':ke[0]=1e6
tr=np.r_[tr,(bjd-ref)/365.25];rv=np.r_[rv,kr];rerr=np.r_[rerr,ke]
j=np.r_[j,[4,4,4]];h=np.r_[h,inner]
R=np.c_[np.eye(5)[j],h]
