"""Source-wise independent AL diagnostics. No simulated labels or fitted periods used."""
import numpy as np
def features(a,Y):
    t,b,p,w=a[:,:4].T
    t=(2*t-t[0]-t[-1])/(t[-1]-t[0])
    y=Y.T/w[:,None]
    s,c=np.sin(b),np.cos(b)
    g=np.r_[0,np.cumsum(np.diff(a[:,0])*365.25>4)]
    z={}
    h=np.column_stack([np.cos(3*b),np.sin(3*b),np.cos(5*b),np.sin(5*b)])
    for clean in [0,1]:
        tag='j%d_'%clean
        A=np.column_stack([s,c,t*s,t*c,p])
        if clean:A=np.column_stack([A,h])
        A=np.column_stack([A]+[f*t**i for i in range(2,6) for f in (s,c)])/w[:,None]
        Q,R=np.linalg.qr(A,mode='reduced')
        b0=5+4*clean
        v=Q.T@y
        base=y-Q[:,:b0]@v[:b0]
        chi=(base**2).sum(0)
        robust=np.minimum(base**2,16.).sum(0)
        def press(q,beta):
            # Linear deleted-visit prediction with a small stabilizer.
            cv=0;idx=np.r_[0,np.flatnonzero(np.diff(g))+1,len(t)]
            for i,j in zip(idx[:-1],idx[1:]):
                u=q[i:j]
                rr=beta[i:j]
                if j-i==1:
                    r=rr/max(1.0-(u*u).sum(),1.e-6)
                elif j-i>q.shape[1]:
                    r=rr+u@np.linalg.solve(np.eye(u.shape[1])*(1+1e-6)-u.T@u,u.T@rr)
                else:
                    r=np.linalg.solve((1+1e-6)*np.eye(j-i)-u@u.T,rr)
                cv+=np.minimum(r*r,100.).sum(0)
            return cv
        p0=press(Q[:,:b0],base)
        for i in range(2,6):
            k=b0+2*(i-1)
            e=y-Q[:,:k]@v[:k]
            r=(e**2).sum(0)
            d=tag+str(i)
            z[d+'chi']=r/(len(t)-k)
            z[d+'partial']=(v[k-2:k]**2).sum(0)/np.maximum(1,r/(len(t)-k))
            z[d+'gain']=1-r/np.maximum(1e-10,chi)
            z[d+'rob']=robust-np.minimum(e**2,16.).sum(0)
            if i in [3,5]:
                z[d+'press']=1-press(Q[:,:k],e)/np.maximum(.01,p0)
            if i>=4:
                # Local oscillatory scale from the second and fourth derivatives,
                # using the actual time basis. Only a weak proxy for eccentric orbits.
                coef=np.linalg.pinv(R[:k,:k],rcond=1e-9)@v[:k]
                acc=coef[b0:b0+2]
                snap=coef[b0+4:b0+6]
                sa=np.sqrt((acc**2).sum(0));ss=np.sqrt((snap**2).sum(0))
                z[d+'opp']=-(acc*snap).sum(0)/np.maximum(1e-20,sa*ss)
                z[d+'period']=np.pi*np.ptp(a[:,0])*365.25*np.sqrt(sa/np.maximum(1e-18,12*ss))
    return {k:v.astype('float32') for k,v in z.items()}
