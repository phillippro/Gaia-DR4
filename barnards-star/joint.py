"""Conditional circular-orbit pilot. Units: Julian years from 2017.5, mas, m/s."""
import argparse
from pathlib import Path
import numpy as np
from scipy.stats import qmc
from scipy.special import logsumexp

sin, cos = np.sin, np.cos
pi = np.pi
MAS = 206264806.247
PM = np.array([-801.95, 10368.16])
PLX = 546.97
D = MAS/PLX
C = 299792.458/4.74047


def propagate(t, light=True):
    """Solve differential light time relative to reference emission in au/yr."""
    v = np.r_[PM/PLX, -111.14231/4.74047]
    u = t.copy()
    for _ in range(5):
        xyz = u[:, None]*v + [0, 0, D]
        r = np.linalg.norm(xyz, axis=1)
        if light:
            u = t-(r-D)/C
    return u, MAS*xyz[:, :2]/xyz[:, 2:], D/r


def read(ccd, folder, floor, trend, omit):
    g,t,a,p,w,e = np.loadtxt(ccd).T
    s,c = sin(np.radians(a)), cos(np.radians(a))
    u,xy,k = propagate(t)
    y = w-s*xy[:,0]-c*xy[:,1]-p*k*PLX
    X = np.array([s,c,p*k,s*u*k,c*u*k]).T
    ok = e < 1
    for _ in range(4):
        b = np.linalg.lstsq(X[ok],y[ok],rcond=None)[0]
        ok = (e < 1) & (abs(y-X@b)<6*np.hypot(e,.12))
    print('Gaia',len(t),ok.sum(),len(set(g[ok])), 'RMS mas',np.std((y-X@b)[ok]),'delta',b)
    rows = []
    for i in np.unique(g[ok]):
        j = (g==i)&ok
        weights = 1/(e[j]**2+.12**2)
        rows.append(np.r_[np.average(np.c_[u,s,c,y,X][j],axis=0,weights=weights),
                          np.hypot(floor,weights.sum()**-.5)])
    G = np.array(rows)
    # Hip IAD in its own local frame. Marginalize two free frame offsets.
    _,_,dt,p,hx,hy,res,err = np.loadtxt(folder/'GJ699_hip2.abs',skiprows=1).T
    th = dt-26.25
    uh,xy,k = propagate(th)
    rot = np.radians(269.45402263-269.44816739)*sin(np.radians(4.7))
    sx,cy = hx-rot*hy,hy+rot*hx
    yh = res+(hx*(-798.58)+hy*10328.12)*dt+p*(548.31-PLX*k)
    yh -= sx*(xy[:,0]-xy[:,0].mean())+cy*(xy[:,1]-xy[:,1].mean())
    H = np.c_[uh,sx,cy,yh,sx,cy,p*k,sx*uh*k,cy*uh*k,np.hypot(err,2.16)]
    n = len(G)
    A = np.vstack((G,H))
    # Free frame offset prevents use of absolute position difference.
    Z = np.c_[A[:,4:9],A[:,1:3]*(np.arange(len(A))>=n)[:,None]]
    print('Hip',len(H))
    rv = []
    for idx,name in enumerate(['APF','HARPSpost','HARPSpre','KECK','PFS','UVES']):
        if name == omit:
            continue
        jd,v,dv = np.loadtxt(folder/'rv_pexo'/('GJ699_'+name+'.rv'),skiprows=1).T
        assert np.all(dv>0)
        nights = []
        for day in np.unique(np.floor(jd)):
            j = np.floor(jd)==day
            weights = dv[j]**-2
            nights.append([np.average(jd[j],weights=weights),np.average(v[j],weights=weights),weights.sum()**-.5])
        jd,v,dv = np.array(nights).T
        tr = (jd-2451545)/365.25-17.5
        # Historical input assumed secular-acceleration corrected.
        sig = max(1.,1.4826*np.median(abs(v-np.median(v))))
        j = abs(v-np.median(v))<6*sig
        jitter = max(1.,np.sqrt(max(0,np.var(v[j])-np.median(dv[j]**2))))
        print(name,len(v),j.sum(),round(jitter,2),round(np.polyfit(tr[j],v[j],1)[0],2))
        rv.extend(np.c_[tr,v-np.median(v),np.hypot(dv,jitter),tr*0+idx][j])
    tr,vr,sr,idx = np.array(rv).T
    phase = 2*pi*tr[:,None]*365.25/[2.340,3.154,4.124,6.74]
    R = np.c_[np.eye(len(set(idx)))[np.unique(idx,return_inverse=True)[1]],sin(phase),cos(phase)]
    if trend:
        R = np.c_[R,tr]
    from scipy.linalg import block_diag
    return (A,propagate(tr)[0],np.r_[A[:,3],vr],np.r_[A[:,-1],sr],block_diag(Z,R))


def basis(A,tr,a):
    omega = 2*pi*np.sqrt(.16/a**3)
    t,s,c = A[:,:3].T
    x,y = cos(omega*t),sin(omega*t)
    B = np.zeros((len(t)+len(tr),6))
    B[:len(t),:4] = .01026*a*np.c_[s*x,s*y,c*x,c*y]
    B[len(t):,4:] = 3.00349e-6/.16*a*omega*4740.47*np.c_[-sin(omega*tr),cos(omega*tr)]
    return B


def orientation(z):
    node,phase,i = 2*pi*z[:,0],2*pi*z[:,1],2*z[:,2]-1
    U = np.array([cos(node),sin(node),i*0])
    V = np.array([-sin(node)*i,cos(node)*i,np.sqrt(1-i*i)])
    return np.stack((U*cos(phase)+V*sin(phase),-U*sin(phase)+V*cos(phase)),axis=1).reshape(6,-1).T


def run(args):
    A,tr,y,err,X = read(args.ccd,args.folder,args.floor,not args.no_trend,args.omit)
    from scipy.linalg import solve_triangular
    err[len(A):] *= args.scale
    cov = np.diag(err**2)
    cov[len(A):,len(A):] += args.red**2*np.exp(-abs(tr[:,None]-tr)*365.25/args.days)
    L = np.linalg.cholesky(cov)
    def whiten(x):
        return solve_triangular(L,x,lower=True)
    Q = np.linalg.qr(whiten(X))[0]
    def project(x):
        return x-Q@(Q.T@x)
    r = project(whiten(y))
    def model(a):
        return project(whiten(basis(A,tr,a)))
    grid = np.linspace(1,3,161)
    bank = np.vstack([np.linalg.qr(model(a))[0].T for a in grid])
    def peaks(scores):
        power = (scores.reshape(len(grid),6,-1)**2).sum(axis=1)
        return power.max(axis=0),grid[power.argmax(axis=0)]
    rng = np.random.default_rng(699)
    def noise(n):
        return bank@rng.normal(size=(len(r),n))
    null = np.concatenate([peaks(noise(250))[0] for _ in range(16)])
    threshold = np.quantile(null,.99)
    peak,loc = peaks(bank@r)
    print('N, chi2/dof, peak, au, 99%, FAP',len(y),r@r/(len(r)-len(Q.T)),peak,loc,threshold,(1+sum(null>=peak[0]))/4001)
    O = orientation(qmc.Sobol(3,seed=87937).random_base2(14))
    mass = np.arange(0,40.01,.1)
    # Log evidence ratio to zero mass, uniform mass prior, conditional on radius.
    rows = []
    for a in (1,1.45,1.5,2,2.5,3):
        B = model(a)
        linear = O@(B.T@r)
        quad = np.sum((O@(B.T@B))*O,axis=1)
        lp = np.array([logsumexp(m*linear-.5*m*m*quad) for m in mass])
        prob = np.exp(lp-lp.max())
        cdf = np.cumsum((prob[1:]+prob[:-1])/2)
        upper = np.interp(.95,cdf/cdf[-1],mass[1:])
        print("radius, logBF",a,round(lp.max()+np.log(cdf[-1]/(len(O)*400)),3))
        count = np.zeros((5,2))
        for _ in range(4):
            signal = (bank@B)@orientation(rng.random((250,3))).T
            eps = noise(250)
            for j,m in enumerate([3,5,10,17,25]):
                power,found = peaks(eps+m*signal)
                hit = power>threshold
                count[j] += [hit.sum(),(hit&(abs((found/a)**1.5-1)<.2)).sum()]
        rows.append(np.r_[a,upper,count.ravel()/1000])
        print(rows[-1])
    np.savetxt(args.out,rows,delimiter=',',fmt='%.4f',header='au,M95,'+','.join(f'detect{m},recover{m}' for m in [3,5,10,17,25]),comments='')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--scale',type=float,default=1.)
    parser.add_argument('--days',type=float,default=300.)
    parser.add_argument('--red',type=float,default=1.5)
    parser.add_argument('--omit',default='')
    parser.add_argument('ccd')
    parser.add_argument('folder',type=Path)
    parser.add_argument('--floor',type=float,default=.12)
    parser.add_argument('--no-trend',action='store_true')
    parser.add_argument('--out',default='pilot.csv')
    run(parser.parse_args())
