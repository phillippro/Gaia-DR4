"""Recovery against Gaussian noise and the actual projected residuals.
A whole visit is sign-randomized together for a separate empirical stress test.
"""
from scan_power import *
import csv
BINS=[(10.,20.),(20.,40.),(40.,80.),(80.,150.),(150.,250.),(250.,400.),(400.,650.),(650.,1000.),(28.,36.)]
MASS=[.1,.25,.5,.75,1.,1.5,2.,3.,4.,5.,7.,10.,13.]
TASKS=[(n,0.) for n in keys]+[('j1633',.50),('j1559',.50)]
def observed(a,i,n0,seed):
    ref=R/f'null_{a.a["pair"]}_fitted_5.csv'
    gauss=read(ref)[0]
    cut=float(gauss['cut'])
    obs,p=a.peaks(a.scan(a.y[None]));obs=obs[0];p=p[0]
    rng=np.random.default_rng(seed)
    groups0=groups(a.t);L=a.C@a.H.T
    r=L@a.y
    assert np.max(abs(a.H@r-a.y))<1.e-6
    base=dict(**a.a,corr=TASKS[i][1],visits=len(set(groups0)),zA=obs[0],zB=obs[1],PA=p[0],PB=p[1])
    results=[]
    for law in ('normal','sign'):
        peaks=[]
        for j in range(0,2*n0,96):
            n=min(2*n0-j,96)
            if law=='normal':
                noisy=rng.normal(size=(n,len(a.y)))
            else:
                flags=2.*rng.integers(0,2,size=(n,groups0.max()+1))-1.
                noisy=(flags[:,groups0]*r)@a.H.T
            peaks.append(a.peaks(a.scan(noisy))[0])
        peaks=np.concatenate(peaks);both=peaks.max(axis=1)
        h=np.quantile(both[:n0],.99)
        z=both[n0:]
        count=lambda m,y:(1.+np.sum(m>=y))/(1+len(m))
        results.append(dict(**base,law=law,n=n0,seed=seed,train99=h,validation=np.mean(z>h),
            p_any=count(z,max(obs)),p_A=count(z,obs[0]),p_B=count(z,obs[1]),
            p_Bonly=count(peaks[n0:,1],obs[1]),p_Aonly=count(peaks[n0:,0],obs[0]),fixed_gauss=cut,
            fixed_false=np.mean(z>cut)))
    return results,r
def trial(a,i,b,h,cut,r,n,seed):
    rng=np.random.default_rng(seed)
    lo,hi=BINS[b]
    z=qmc.Sobol(6,scramble=True,seed=seed+112).random_base2(int(np.log2(n)))
    P=lo*(hi/lo)**z[:,0:1]
    phi,e,c,o,w=(z[:,1:]*np.array([TAU,.75,2.,TAU,TAU])).T;c-=1.
    x,y=epoch(a.t[None,:],P,e[:,None],phi[:,None])[0]
    rot=lambda y:(np.cos(y[:,None]),np.sin(y[:,None]))
    co,si=rot(w);xx=x*co-y*si;yy=c[:,None]*(y*co+x*si)
    co,si=rot(o)
    pos=a.u*(co*xx-si*yy)+a.v*(si*xx+co*yy)
    base=(pos*a.masks[1])@a.H.T
    count=np.zeros((len(MASS),3,4))
    q=np.array(MASS)/(a.M*MJ);alpha=a.scale(P,q[None])
    # Exact observed residuals include astrophysical signals, outliers,
    # and any systematics. Gaussian designs give a different question.
    G=groups(a.t)
    for off in range(0,n,64):
        idx=slice(off,min(n,off+64))
        size=len(base[idx])
        wild=(rng.integers(0,2,size=(size,G.max()+1))*2.-1.)[:,G]*r
        noise=[a.scan(rng.normal(size=(size,len(a.y)))),a.scan(a.y[None]),a.scan(wild@a.H.T)]
        delta=a.scan(base[idx])
        for j in range(len(MASS)):
            signal=delta*alpha[idx,j,None,None,None]
            for k,t in enumerate(noise):
                peaks,period=a.peaks(t+signal)
                site=peaks[:,1]>peaks[:,0];power=peaks.max(1)>cut[k]
                freq=abs(period[:,1]/P[idx,0]-1.)<.10
                count[j,k]+=np.array([power,power&site,power&site&freq,power&~site]).sum(axis=1)
    rows=[]
    for j,m in enumerate(MASS):
        for k,law in enumerate(('normal','observed','sign')):
            row=dict(**a.a,corr=TASKS[i][1],sample=law,lo=lo,hi=hi,repetition=h,band=b,
                     m=m,q=q[j],alpha50=np.median(alpha[:,j]),n=n,seed=seed,cut=cut[k])
            for w,name in enumerate(['power','location','recovered','wrong']):row[name]=count[j,k,w]/n
            rows.append(row)
    return rows
def run(i,test=False):
    name,c=TASKS[i];a=Projection(name,'fitted',5,c)
    null,r=observed(a,i,256 if test else 8192,782003+149*i)
    thresholds=[null[0]['train99'],null[0]['train99'],null[1]['train99']]
    start=time.time();rows=[]
    for b in range(1 if test else len(BINS)):
        for rep in range(2):
            rows.extend(trial(a,i,b,rep,thresholds,r,64 if test else 1024,915703+300*i+2*b+rep))
        print(name,c,b,time.time()-start,flush=True)
    for row in rows:
        assert 1.>=row['power']>=row['location']>=row['recovered']>=0. and abs(row['power']-row['location']-row['wrong'])<1.e-7
    if not test:
        save(R/('calib_%d.csv'%i),null)
        save(R/('curve_%d.csv'%i),rows)
if __name__=='__main__':run(int(sys.argv[1]),len(sys.argv)>2)
