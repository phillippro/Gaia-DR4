"""Velocity-resolved fits with positive Gaussian broadening kernels to the APOGEE spectra."""
from spectra import *
from scipy.optimize import nnls
from scipy.ndimage import gaussian_filter1d
def regress(T,y):
    A=T.T@T
    return np.linalg.solve(A+np.eye(len(A))*.009*np.mean(A.diagonal()),T.T@y)
def kernel(u,par):
    z=par.reshape(-1,3);v,b,a=z.T
    g=np.exp(-.5*((u[:,None]-v)/b)**2)
    return (g/g.sum(0))@a
def fit(T,y,u):
    # Orthogonal reduction preserves squared-error differences.
    q,r=np.linalg.qr(T,mode='reduced')
    z=q.T@y
    a=regress(T,y);pks=find_peaks(gaussian_filter1d(a,1),distance=4)[0]
    pks=sorted(pks,key=lambda j:-gaussian_filter1d(a,1)[j])
    starts=[u[j] for j in pks[:5]]
    def solve(st):
        obj=lambda p:r@kernel(u,p)-z
        lo=np.tile([-122.,4.,0.],len(st)//3);hi=np.tile([148.,46.,2.],len(st)//3)
        res=least_squares(obj,np.clip(st,lo+.001,hi-.001),bounds=(lo,hi),ftol=5.e-7,max_nfev=180,x_scale='jac')
        return res
    fitlist=[solve([starts[0],21.,.85])]
    for count in range(2,4):
        prev=fitlist[-1].x
        seeds=[list(prev)+[v,12.,.12] for v in starts+[starts[0]-46.,starts[0]+46.]]
        seeds.append(np.ravel([[v,17.,.3] for v in [-55,22,85][:count]]))
        fitlist.append(min([solve(p) for p in seeds],key=lambda p:p.cost))
    return [p.x for p in fitlist],a
if __name__=='__main__':
    o=np.load('results/v1096.npz');u=np.arange(-150,181,5.)
    rows=[]
    for n in [0,3]:
        B=template(n)(grid[:,None]-u[None,:])
        for j,(z,m) in enumerate(zip(o['y'],o['mask'])):
            groups=np.arange(len(z))//90%2
            scores=[];fitted=[]
            for train in [-1,0,1]:
                use=m if train<0 else (m&(groups==train))
                val=m if train<0 else (m&(groups!=train))
                T=B[use]-B[use].mean(0);y=z[use]-z[use].mean()
                sols,a=fit(T,y,u)
                scores.append([np.sum(((z[val]-z[val].mean())-(B[val]-B[val].mean(0))@kernel(u,p))**2) for p in sols])
                fitted.append(sols[-1].reshape(3,3))
            gain=100*(1-np.array(scores)[1:,2]/np.array(scores)[1:,1])
            g2=100*(1-np.array(scores)[1:,1]/np.array(scores)[1:,0])
            v=fitted[0][np.argsort(fitted[0][:,0])]
            from scipy.optimize import linear_sum_assignment
            h=np.array([q[linear_sum_assignment(abs(v[:,0,None]-q[None,:,0]))[1]] for q in fitted[1:]])
            row=dict(mjd=o['mjd'][j],JD=o['t'][j],template=n,gain2_mean=g2.mean(),gain3_mean=gain.mean(),gain3_min=gain.min())
            for i,(p,b,a) in enumerate(v):
                row.update({f'v{i}':p,f'sigma{i}':b,f'line_weight{i}':a,f'half_diff{i}':abs(h[0,i,0]-h[1,i,0])})
            rows.append(row)
            print(n,row['mjd'],np.round(v[:,0],1),np.round(v[:,2],2),np.round(gain,2),flush=True)
    pd.DataFrame(rows).to_csv('results/tau_lines.csv',index=False)
