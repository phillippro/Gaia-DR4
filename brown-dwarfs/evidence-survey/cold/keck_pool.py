"""Reduce on the compute node and retain joint orbits for future predictions.

Weight the two possible signs of the long line-of-sight orbit separately.
Store only the Keck centroid fits with complete raw parameters.
"""
from keck_direct import *
from scipy.special import expit
from scipy.stats import qmc
from radial import matrix
PICK=RAW.parent/'keck_samples'
TAB=BASE/'pool'
def load_one(i,branch):
    stem=f'core_std_main_equal_{branch}_{i}'
    info=vl.read(BASE/(stem+'.csv'))
    out={}
    raw=RAW/(stem+'.npz')
    with np.load(raw)as v:
        for k in v.files:
            if k not in ('origin_row','origin_ix'):out[k]=v[k]
        if 'U'not in v:out['U']=np.load(RAW/'coords'/(stem+'.npy'))
    n=len(out['ln']);assert n==131072
    for name in ('sky','s15','hhalf','s25','analog','drift'):
        z=next(r for r in info if r['test']==name and int(r['cut'])==5)
        q=measure(out,name)
        assert abs(float(z['ln'])-(logsumexp(q)-np.log(n)))<1.e-8
    out['rep']=np.full(n,i,dtype=np.int16)
    out['row']=np.arange(n,dtype=np.int32)
    return out
def measure(a,k):
    extra=a['l'+k]+a['raw']if k!='sky'else 0.
    return np.where(a['guard']>=5.,a['ln']+extra,-np.inf)
def select(d,k,size,seed):
    # Systematic resampling followed by an independent random permutation.
    z=measure(d,k);w=np.exp(z-logsumexp(z));u=np.cumsum(w)
    n=len(z)
    rng=np.random.default_rng(seed)
    x=(rng.random()+np.arange(size))/size
    ix=np.searchsorted(u/u[-1],x);rng.shuffle(ix)
    sample={t:v[ix]for t,v in d.items()if not t.startswith('l') or t in ('longP','longE')}
    if k=='sky':chance=np.full(size,.5)
    else:chance=expit(d['node'+k][ix])
    sample['sign']=np.where(rng.random(size)<=chance,1.,-1.)
    return sample,w
def reduce_one(branch,tag,first,nrep,size=65536):
    act,site=OPS[branch]
    r=range(first,first+nrep)
    vals=[load_one(i,branch)for i in r]
    data={key:np.concatenate([h.pop(key)for h in vals])for key in list(vals[0])}
    assert len(data['ln'])==131072*nrep
    PICK.mkdir(exist_ok=True);TAB.mkdir(exist_ok=True)
    rows=[]
    for k in ('sky','s15','hhalf','analog','drift'):
        seed=nam(f'pool_{tag}_{branch}_{k}')
        s,w=select(data,k,size,seed)
        alpha=s['pi']*s['L'][:,3]*abs(s['fraction']-s['bG'])
        s['alphaLong']=alpha
        if site:
            m=s['Bmass']
            s['bp_days']=s['B'][:,0]*(1.-vl.L_B)
            s['mi']=mutual(s)
            host=s['m'+str(site)]
            s['periRJ']=s['B'][:,3]*(host+m)/m*(1.-s['Be'])/RJ
            s['ampUndiluted']=s['B'][:,3]*s['pi']
            s['short_incl']=np.degrees(np.arccos(-s['B'][:,4]))
            # The tertiary in the hierarchy test is the other luminous member.
            outer=s['L']
            rest=s['m'+str(3-site)]/(m+host)
            cutoff=2.8*((1.+rest)*(1.+outer[:,1])/np.sqrt(1.-outer[:,1]))**.4*(1.-.3*s['mi']/180.)
            s['MA']=s['guard']*(1.+s['Be'])/cutoff
        p=measure(data,k)
        flag=dict(key='w12',tag=tag,branch=branch,test=k,seed=seed,nrep=nrep,proposed=len(w),sample=size,
            integral=logsumexp(p)-np.log(len(p)),ess=1./(w@w),peak=max(w),unique=len(np.unique(np.column_stack((s['row'],s['rep'])),axis=0)),
            node=np.mean(s['sign']==1.),primary_high=w@(data['m1']>80.),secondary_high=w@(data['m2']>80.))
        if site:
            flag.update(p_m1=w@(data['Bmass']<1.),p_m5=w@(data['Bmass']<5.),p_m10=w@(data['Bmass']>10.),
                    p_P1=w@(data['BP']<1.),p_P5=w@(data['BP']<5.),p_P10=w@(data['BP']>10.),
                    p_q01=w@(data['q']>.10),p_q005=w@(data['q']>.05),p_q001=w@(data['q']<.01),
                    p_MA=(s['MA']>1.).mean(),p_tilt=(s['mi']>90.).mean(),p_8=w@(data['guard']>=8.))
        # Large tables are evaluated on the stratified sample. Check the
        # primary marginal quantiles against direct weighted estimates.
        prior=np.full(size,1./size)
        for v in ('m1 m2 longP longE bK bG alphaLong q Bmass BP Be Balpha BK short_incl periRJ mi MA Amass AP AK Aalpha deltaA deltaB deltaLong guard').split():
            if v not in s:continue
            qstats(flag,v,prior,s[v])
        if site:
            other={}
            qstats(other,'m',w,data['Bmass'])
            flag['qcheck']=abs(other['m50']-flag['Bmass50'])
            assert flag['qcheck']<.20
        rows.append(flag)
        # Store the phase and angular solutions once. These draws may
        # later be revisited for dynamics, cadence or held-out tests.
        np.savez_compressed(PICK/f'{tag}_{branch}_{k}.npz',**s)
        print(branch,k,flag['ess'],flag['peak'],flag.get('Bmass50'),flag.get('BP50'),flag.get('Balpha50'),flush=True)
    write(TAB/f'{tag}_{branch}.csv',rows)
def mutual(s):
    a,b=s['L'],s['B']
    c,d=a[:,4],b[:,4]
    v=c*d+s['sign']*np.sqrt((1.-c*c)*(1.-d*d))*np.cos(a[:,5]-b[:,5])
    return np.rad2deg(np.arccos(np.clip(v,-1.,1.)))
def main():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    tag,branches,r0,n=sys.argv[1:5]
    b=branches.split(',')[idx]
    reduce_one(b,tag,int(r0),int(n))
if __name__=='__main__':main()
