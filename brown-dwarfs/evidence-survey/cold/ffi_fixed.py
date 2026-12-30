"""Fixed-frequency checks of ZTF and TESS variability on the same sky.

Fit the additional control stars already in the TESS scene. Test the
phase at the reported frequency in both the apertures and deblended
channels. Calibrate scores with temporal blocks. These trials are not
a second blind search. A period selected on the same images requires
a separate, global calibration.
"""
from ffi_archive_period import aps,process
from ffi_harmonic import *
from collections import Counter
from ground_search import controls
from scipy.linalg import block_diag
def test_list(key):
    controls()
    TESTS.update(monthAlias=1.0350508303051875,ztf33B=.545861608711826,
                 ztf33A=1.03027755,ztf30A=.34653693616030057,ztf23B=.1716216,
                 box33=14.32655645580973,spoc=1.0302603352086)
    names={'w33':'monthAlias Gaia spoc rot short33 ztf33B ztf33A b33 c33 box33',
           'w23':'monthAlias rv1 rv2 rv3 rv4 gaia23 ztf23B a23s a23q b23',
           'w30':'monthAlias ztf30A a30 b30 c30'}[key].split()
    return {k:TESTS[k]for k in names}
def alt(key,site,method):
    raw=reader(key)
    blocks=[]
    with np.load(B/'controls.npz')as z:
        for d in raw:
            pref=f'{key}_{d.s}_{site}_'
            if pref+'flux' not in z:continue
            d.t+=z[pref+'sec']/86400.
            d.y=z[pref+'flux'].astype(float)
            d.sig=z[pref+'sigma'].astype(float)
            d.ref=float(z[pref+'ref'])
            d.site=site
            blocks.append(process(d,method,False))
    assert len(blocks)>=3
    gid=np.repeat(np.arange(len(blocks)),[len(a.t)for a in blocks])
    cat=lambda name:np.concatenate([getattr(a,name)for a in blocks])
    t=cat('t');w=cat('w');norm=w.mean()
    lab=dict(key=key,case='field',site=site,method=method,selection='all',fast=0)
    return SimpleNamespace(lab=lab,blocks=blocks,gid=gid,t=t,dt=cat('dt'),y=cat('y'),w=w/norm,sd=norm**(-.5),freq=1./np.ptp(t))
def menu(kind):
    plans=[]
    for k in ('w23','w30','w33'):
        if kind=='ap':
            plans.extend((k,s,b,'time')for s in (['QLP']if k=='w30'else ['QLP','SPOC'])for b in ('cal','raw'))
        else:
            apt={'w33':'H','w30':'T','w23':'M'}[k]
            modes=['main'] if kind=='scene' else ['linear','time']
            plans.extend((k,'full',s,m)for s in ('A','B','C',apt)for m in modes)
            cols=Counter(x['label']for x in rd(U/'field_controls.csv')if x['key']==k)
            plans.extend((k,'field',s,m)for s,n in sorted(cols.items())if n>=3 and (s=='D'or kind=='scene')for m in modes)
    return plans
def scores(q,tests,n):
    intervals=[];waves=[];labels=[];sec=[];top=[]
    for k,p in tests.items():
        f=1./p
        a,b=q.row(k,f,f)
        off=np.arange(-9,10)*q.h.freq/6.
        intervals.append(slice(len(waves),len(waves)+len(off)))
        for y in f+off:
            Z=q.explicit(y)[3]
            waves.append(np.linalg.qr(Z,mode='reduced')[0])
        labels.append(k);sec+=b
        a['t2500']=((a['phase_max']-(2500.-q.epoch)/p+.5)%1.)-.5
        top.append(a)
    A=np.column_stack(waves)
    def power(x):
        a=A.T@x
        return a[::2]**2+a[1::2]**2
    obs=power(q.r)
    err=max(abs(obs[9::19]-np.array([v['power']for v in top])))
    assert err<1.e-5,err
    out=[]
    for scheme in ('0.45','2.0'):
        sd=seed(str([q.lab,'timechecks',scheme]))
        rng=np.random.default_rng(sd)
        v=[]
        for j in range(0,n,56):
            y=block_sign(q.t,min(56,n-j),rng,scheme)
            v.append(power(y*q.r[:,None]))
        null=np.column_stack(v)
        # Score under the same shifts, retaining covariance between
        # nearby periods. The exact and local tests differ in trials.
        maximum=np.max(null,axis=0)
        for k,i in zip(labels,intervals):
            for name,y,x in [('fixed',obs[i][9],null[i][9]),('local',max(obs[i]),np.max(null[i],axis=0))]:
                a=np.count_nonzero(x>=y)
                b=np.count_nonzero(maximum>=y)
                out.append(dict(**q.lab,period=tests[k],label=k,trial=name,scheme=scheme,seed=sd,n=n,
                       power=y,q95=np.quantile(x,.95),q99=np.quantile(x,.99),ge=a,p=(1.+a)/(1.+n),
                       all_ge=b,joint=(1.+b)/(1.+n),check=err))
    return top,sec,out
def main():
    tag,kind,num=sys.argv[1:4];num=int(num)
    job=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    key,mode,site,method=menu(kind)[job]
    targets=test_list(key)
    if mode=='full':h=series(key,mode,site,method,False)
    elif mode=='field':h=alt(key,site,method)
    else:h=aps(key,mode,site)
    start=time.perf_counter()
    # Only the fixed trials enter the calibration. Retain the maximum
    # of the grid for inspection and validation of the FFT.
    q=Period(h,fmin=1./16.)
    a,b,c=scores(q,targets,num)
    root=U/tag;root.mkdir(exist_ok=True)
    for label,t in [('tests',a),('segments',b),('cal',c)]:
        save(root/f'{label}_{job}.csv',t)
    j=np.argmax(q.pow)
    z=next(r for r in a if r['label']=={'w23':'rv1','w30':'ztf30A','w33':'short33'}[key])
    save(root/f'check_{job}.csv',[dict(**h.lab,P=1./q.f[j],max=q.pow[j],n=len(h.t),span=np.ptp(h.t),
           ref=np.median([x.d.ref for x in h.blocks]),rank=max(len(x.X.T)for x in h.blocks),
           sectors=len(h.blocks),fft=q.prec,metric=q.mat)])
    print(key,mode,site,method,len(h.t),1./q.f[j],q.pow[j],z['power'],z['amplitude'],time.perf_counter()-start,flush=True)
if __name__=='__main__':main()
