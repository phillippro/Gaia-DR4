"""Blind recovery of injected signals in actual wide-orbit posterior draws.
Run a single system per Slurm task. Alternate integrations, same old data.
"""
from absolute_screen import *
from sum_search import transform,templates,peaks,threshold,check_search
import time
def io_rows(name):
    with (DEST/name).open()as fp:return list(csv.DictReader(fp))
def prepare(k,plan,rep,speed):
    rows=[r for r in CAL if r['hd']==k and r['program']==plan]
    v=[r for r in io_rows('modes_project.csv') if r['hd']==k and r['program']==plan and int(r['rep'])==rep]
    t,Q,b=transform(rows,v)
    f,G,status=calibration(k,plan,rep,t,Q,speed,732810+int(k)*401+rep*41+len(t))
    return t,Q,b,f,G,status

def calibration(k,plan,rep,t,Q,speed,seed):
    f,G,X,low=templates(t,Q)
    err,_=check_search(t,Q)
    rng=np.random.default_rng(seed)
    size=2048 if speed else 65536
    z=rng.normal(size=(size,len(Q)))
    null,_=peaks(z,f,G)
    test,_=peaks(rng.normal(size=z.shape),f,G)
    a,nn=threshold(null)
    fam,l=threshold(null,14) if not speed else (a,nn)
    assert a<=fam
    status=dict(hd=k,plan=plan,rep=rep,df=len(Q),nf=len(f),min_ratio=low,dense_err=err,
                n_cal=size,single_k=nn,multi_k=l,single=a,multi=fam,
                validate=int(sum(test>a)),validate_multi=int(sum(test>fam)))
    return f,G,status

def frequencies(freq,p,T):
    """Disjoint partition of winning frequencies after a fixed 10% period test."""
    good=np.abs(1./(freq*p)-1.)<=.10
    yearly=np.minimum(abs(freq-(1/p+1/YR)),abs(freq-abs(1/p-1/YR)))<=.5/T
    harmonics=(abs(1./(freq*p)-.5)<=.05)|(abs(1./(freq*p)-2.)<=.2)
    return good,yearly&~good,harmonics&~good&~yearly

def run(index,quick=False):
    k=KEYS[index]
    data,meta=read_draws(k,8192)
    records=[];checks=[];nulls=[]
    start=time.perf_counter()
    timing=['three'] if quick else ['three','two']
    for plan in timing:
        for rep in sorted(set(r for r,a in data)):
            if quick and rep:continue
            t,Q,b,f,G,info=prepare(k,plan,rep,quick)
            checks.append(info);df=len(Q);T=np.ptp(t)
            precisions=[30] if quick or plan=='two' else [10,20,30,50]
            for a in (0,1):
                g=data[rep,a];n=len(g['v'])
                old=ref_positions(g,t,[0.],Q)[0]-b
                assert np.quantile(norm(old),.99)<5.
                meta0=dict(hd=k,plan=plan,rep=rep,star=a,df=df)
                # Shared errors across masses and precisions within each plan.
                rng=np.random.default_rng(7302308+int(k)*3+rep*347+a*7105+len(t))
                Z=rng.normal(size=(n,df))
                runs={}
                for sd in precisions:
                    s=np.hypot(sd,sd)
                    z0=Z+old/s
                    score,nu=peaks(z0,f,G)
                    one=info['single']+5./s;many=info['multi']+5./s
                    wide=ncx2.isf(.01,df,(5./s)**2)
                    first=score>one;all14=score>many
                    nulls.append(dict(**meta0,sigma=sd,single=one,multi=many,n=n,
                        fp=int(first.sum()),fp14=int(all14.sum()),fp_unprotected=int((score>info['single']).sum()),
                        outside=int((norm(old)>5.).sum()),energy=int((norm(z0)**2>wide).sum())))
                    runs[sd]=(z0,s,wide,first,all14,one,many)
                seeds=np.random.default_rng(740913+101*index+7*rep+a)
                for per,sig,copy,mask,factor,mb,alpha,err in cells(t,[0.],Q,g,seeds,PER):
                    assert np.max(np.abs(copy))<1.e-8
                    if quick and per not in (171.4,365.25):continue
                    for sd,(z0,s,wide,first,all14,one,many)in runs.items():
                        for mass in ([.4]if quick else [.4,1.]):
                            good=mask&(mass<=mb/11.)
                            pair=good&(mass*factor<=13.)
                            u=z0+(mass/s)*sig
                            score,nu=peaks(u,f,G)
                            close,yr,harm=frequencies(nu,per,T)
                            flag=score>one
                            strict=score>many
                            def ct(x):return int((x&good).sum())
                            def cp(x):return int((x&pair).sum())
                            records.append(dict(**meta0,sigma=sd,period=per,mass=mass,
                                n=n,kept=int(good.sum()),matched=int(pair.sum()),
                                energy=ct(norm(u)**2>wide),passes=ct(flag),right=ct(flag&close),
                                passes14=ct(strict),right14=ct(strict&close),unshielded=ct(score>info['single']),
                                correct_peak=ct(close),yr_alias=ct(flag&yr),harmonic=ct(flag&harm),
                                other=ct(flag&~(yr|close|harm)),stellar=cp(first),stellar14=cp(all14),
                                twin_B=cp(flag),twin_right=cp(flag&close),twin_B14=cp(strict),twin_right14=cp(strict&close)))
                print(k,plan,rep,a,len(records),round(time.perf_counter()-start,1),flush=True)
    root=('speed_'if quick else 'blind_')+k
    store0(root+'_rates',records);store0(root+'_check',checks);store0(root+'_nulls',nulls)
if __name__=='__main__':
    run(int(os.environ['SLURM_ARRAY_TASK_ID']),sys.argv[1]=='check')
