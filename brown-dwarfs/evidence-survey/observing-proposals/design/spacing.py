"""Choose a two-season design using geometry alone, with the period held fixed."""
from hd import *
from scipy.linalg import eigvalsh
def sample(t): 
    # Detection power for unknown edge-on node and uniform phase.
    sv,R,U,s=projector(t)
    a=sv.T@R@sv
    z=np.linalg.eigvalsh(a)
    z0,z1=z
    tt=np.linspace(0,np.pi,64,endpoint=False)
    lam=np.cos(tt)**2*z[0]+np.sin(tt)**2*z[1]
    out=[]
    for snr in [ref_wobble(.4)/60,ref_wobble(.4)/np.hypot(60,100)]:
        p=ncx2.sf(chi2.isf(.01,4),4,snr**2*lam)
        out.extend([p.min(),p.mean(),p.max()])
    return z0,z1,*out
def design_for_n(n,ws):
    # Build sets of distinct monthly or faster windows for each season.
    # Retain at least a 16 d spacing between target centres.
    w=[[r for r in ws if r['mid_utc'].startswith(str(y))]for y in (2028,2029)]
    t=[times(a)for a in w]
    seed=[np.array([np.argmin(abs(x-y))for y in np.linspace(x.min()+6,x.max()-6,n)])for x in t]
    flat=np.concatenate(t)
    seed=np.r_[seed[0],seed[1]+len(w[0])]
    rng=np.random.default_rng(206893+n)
    def quality(a):
        # Average and worst Fisher eigenvalues with a quadratic baseline.
        # Use uniform dates across the season as a soft regularizer.
        zmat=a-a.mean(axis=-1,keepdims=True)
        x=zmat/365.25
        phase=zmat*2*np.pi/period
        X=np.stack([np.ones_like(x),x,x**2],axis=-1)
        Y=np.stack([np.cos(phase),np.sin(phase)],axis=-1)
        Xt=X.transpose(0,2,1);Yt=Y.transpose(0,2,1)
        gram=Yt@Y-(Yt@X)@np.linalg.solve(Xt@X,Xt@Y)
        e=np.linalg.eigvalsh(gram)
        return .65*e[:,0]+.35*e[:,1]
    k=seed.copy()
    for j in range(6):
        changed=False
        for ix in rng.permutation(2*n):
            yr=int(ix>=n)
            xi=np.arange(len(t[yr]))+yr*len(t[0])
            ok=((flat[xi]-t[yr].min()>=4)&(t[yr].max()-flat[xi]>=4))
            if ix>yr*n:
                ok&=(flat[xi]-flat[k[ix-1]]>=16)&(flat[xi]-flat[k[ix-1]]<=46)
            if ix<(yr+1)*n-1:
                ok&=(flat[k[ix+1]]-flat[xi]>=16)&(flat[k[ix+1]]-flat[xi]<=46)
            if not ok.any():continue
            u=xi[ok]
            r=np.tile(k,(len(u),1));r[:,ix]=u
            best=u[np.argmax(quality(flat[r]))]
            changed|=(k[ix]!=best);k[ix]=best
        if not changed:break
    l=w[0]+w[1]
    return [(tag,[l[r]for r in ids])for tag,ids in [('regular',seed),('optimized',k)]]
def compare():
    ws=[r for r in read(O/'windows.csv')if r['target']=='HD' and abs(float(r['HA_h']))<=2.45]
    rows=[]
    for n in range(6,11):
        for name,out in design_for_n(n,ws):
            t=times(out)
            l,h,lo,mid,hi,lc,mc,hc=sample(t)
            dates=' '.join(r['mid_utc'][:10] for r in out)
            rows.append(dict(n=2*n,plan=name,low=fmt(l),high=fmt(h),worst=fmt(lo,3),mean=fmt(mid,3),
                      best=fmt(hi,3),Bc_edge=fmt(mc,3),min_gap=fmt(np.diff(t).min()),dates=dates))
            print(2*n,name,fmt(lo),fmt(mid),fmt(hi),fmt(np.diff(t).min()),' '.join(d[5:]for d in dates.split()) if n in [8,9] else '')
    save(O/'hd_spacing.csv',rows)
if __name__=='__main__':compare()
