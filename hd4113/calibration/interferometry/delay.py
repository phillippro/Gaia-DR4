"""Group-delay diagnostic in uncalibrated ESO OIFITS. Not a calibrated astrometric point."""
from pathlib import Path
import numpy as np
OUT=Path(__file__).resolve().parents[1]/'work/gravity'
MAS=4.84813681109536e-9
def data():
    with np.load(OUT/'uncalibrated.npz') as z:x=dict(z)
    x['lam']=x['lam'].astype(float)
    x['uv']=np.stack([x['UCOORD'],x['VCOORD']],-1)*MAS
    x['opd']=(x['uv']*x['xy'][:,None,:]).sum(2)
    return x
def diagnostic():
    x=data(); L=x['lam'][0]
    print('wave spread pm',np.ptp(x['lam'],axis=0).max()*1e12)
    f=np.linspace(-1000,1000,2001)
    F=np.exp(-2j*np.pi*np.outer(1.e-6*f,1./L))
    for i in [0,6,7,9,10,11,15,18]:
        y=x['VISDATA'][i].copy()
        y[:,(L<2.e-6)|(L>2.44e-6)]=0
        y[x['FLAG'][i]]=0
        y/=np.sqrt((abs(y)**2).sum(1,keepdims=True))
        A=abs(y@F.T)
        a=A.argmax(axis=1)
        g=x['opd'][i]*1.e6
        def near(q):return np.max(A*(abs(f[None,:]-q[:,None])<12.),axis=1)
        print(i,'pointing',g.round(0),'max',f[a],A.max(1).round(1),'zero',near(g*0).round(1),
              'plus',near(g).round(1),'minus',near(-g).round(1),flush=True)
if __name__=='__main__':diagnostic()
