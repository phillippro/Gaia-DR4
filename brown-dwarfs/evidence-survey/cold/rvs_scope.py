"""Conditional tests for motion of the lines, with shared random signs.

Search exactly the same panels in every randomization. A large effect
can arise from the separation and the rotating Gaia scan even for two
stars with almost constant physical Doppler shifts.
"""
from blend_static import *
import hashlib
TRIALS=['visit','5','63','half','year']
OPTION={'plus':'wrong','minus':'physical','zero':'motion','alminus':'geometry','alplus':'reverse'}
def cases():
    for key in ('w30','w33'):
        for mask in ('all','core','metal'):
            for num in configs(key):
                yield key,mask,'base',num
        for method in ('time','seasons','calibration'):
            for num in configs(key)[:2]:yield key,'all',method,num
def readcase(i):
    key,mask,method,num=list(cases())[i]
    e='mixDemean' if method!='base' else 'mixHold'
    src='mixShapeSeasons' if method!='base' else ('mixShape'if mask=='all'else 'mixShapeBands')
    name=f'{key}_{mask}_{method}_clean_{num}'
    info={r['model']:r for r in rd(F/src/('score_'+name+'.csv'))}
    return key,mask,method,num,e,name,info
def batch(t,key,n,rep,block):
    if block in ('half','year'):
        # Direct enumeration. Include all-positive exactly, with no
        # leverage rescaling. The groups match the seasons in the fit.
        a=np.floor((t-125.)/365.25*(2 if block=='half'else 1)).astype(int)
        u,b=np.unique(a,return_inverse=True)
        assert len(u)<=13
        return 1.-2.*((np.arange(2**len(u))[None,:]>>b.reshape(-1,1))&1),len(u),1
    seed=zlib.crc32(f'jointRVS_{key}_{rep}_{block}'.encode())
    s,ng=resample(t,n,seed,block)
    return s,ng,0
def run(tag,i,n,reps,keep):
    key,mask,method,num,src,name,info=readcase(i)
    lib=Library(key,grid(key)[num],mask,'main','clean',step=1.)
    g,j,l=medoid(key,lib);u,v=profiles(g,j)
    with np.load(F/src/('profile_'+name+'.npz'))as z:
        f=z['f'];vel=z['v'];d=z['d'];b=z['norm'];hat=z['hat']
        assert np.array_equal(z['t'],lib.t)
    A,B=total(lib,u,v,vel,f)
    a0=A-d.sum(-1);b0=B-b
    stat=collapse(margin(a0,b0));tot=collapse(margin(A,B))
    assert min(b0.ravel())>-.001
    labels=[(k,h)for k,h in OPTION.items()if h in info and k in keep.split(',')]
    output=[];summary=[]
    name0=F/tag;name0.mkdir(exist_ok=True)
    lab=dict(key=key,index=i,mask=mask,method=method,num=num,tag=tag,source=src,epochs=len(lib.t),
         template=lib.pair,step=vel[1]-vel[0],vmax=max(vel))
    values={}
    for opt,label in labels:
        I=GROUPS[label]
        vals=[flat(t,I)for t in (a0,b0,b,d)]
        a,e,c,h=vals
        z=tot[label]-stat[label]
        assert abs(z-float(info[label]['ln']))<2.e-6 and abs(stat[label]-float(info[label]['stat']))<2.e-6
        assert abs(conditional(a,e,c,h.sum(-1)[:,None])[0]-z)<1.e-6
        values[opt]=(stat[label],z,a,e,c,h)
    for block in TRIALS:
        buf={s:[]for s in values};hsh=hashlib.sha256()
        for rep in range(1 if block in ('half','year')else reps):
            sign,ng,exact=batch(lib.t,key,n,rep,block)
            hsh.update(sign.astype('i1').tobytes())
            r=sign if exact else sign/np.sqrt(1.-hat[:,None])
            for s,(_,z,a,e,c,x)in values.items():
                y=[]
                for ii in range(0,r.shape[1],256):
                    d0=x@r[:,ii:ii+256]
                    y.append(conditional(a,e,c,d0))
                buf[s].append(np.concatenate(y))
        for s,(t,z,*_)in values.items():
            v=np.concatenate(buf[s])
            if exact:assert abs(v[0]-z)<1.e-7
            m=sum(v>=z-1.e-8);q=(m+1-exact)/(len(v)+1-exact)
            summary.append(dict(**lab,block=block,scenario=s,groups=ng,n=len(v),exact=exact,
                stat=t,ln=z,ge=m,p=q,q95=np.quantile(v,.95),q99=np.quantile(v,.99),checksum=hsh.hexdigest()))
            output.append((f'{block}_{s}',v))
            print(name,block,s,round(z,5),m,len(v),q,flush=True)
    assert len(summary)==len(TRIALS)*len(labels)>0
    save(name0/f'raw_{i}.csv',summary)
    np.savez_compressed(name0/f'values_{i}.npz',**dict(output))
def group(tag):
    root=F/tag
    results=[]
    for key in ('w30','w33'):
        for block in TRIALS:
            opts=[];null=[]
            for i,case in enumerate(cases()):
                if case[0]!=key:continue
                with np.load(root/f'values_{i}.npz') as h:
                    for r in rd(root/f'raw_{i}.csv'):
                        if r['block']!=block:continue
                        opts.append(r);null.append(h[block+'_'+r['scenario']])
            assert len(set(r['checksum']for r in opts))==1
            exact=int(opts[0]['exact'])
            U=np.array(null);V=np.array([float(r['ln'])for r in opts]);s0=np.array([float(r['stat'])for r in opts])
            assert all(int(t['ge'])==sum(v>=u-1.e-8)for t,u,v in zip(opts,V,U))
            groups=dict(reference=lambda r:r['method']=='base'and r['mask']=='all'and r['scenario']=='plus',
                direction=lambda r:r['method']=='base'and r['mask']=='all' and r['scenario']in ('plus','minus'),
                lines=lambda r:r['method']=='base'and r['scenario']=='plus',
                times=lambda r:r['method']!='base'and r['scenario']=='plus',
                any_plus=lambda r:r['scenario']=='plus',any_model=lambda r:True)
            for k,fn in groups.items():
                sel=np.array([i for i,a in enumerate(opts)if fn(a)])
                if not len(sel):continue
                pair=opts[sel[np.argmax(V[sel])]]
                jobs=['max']
                if k in ('reference','direction'):jobs+=['logmean','prior']
                for stat in jobs:
                    def agg(x):
                        v=x[sel]
                        if stat=='max':return v.max(0)
                        if stat=='logmean':return logsumexp(v,axis=0)-np.log(len(v))
                        return logsumexp(v.T+s0[sel],axis=-1)-logsumexp(s0[sel])
                    ref=agg(V);z=agg(U)
                    if exact:assert abs(z[0]-ref)<1.e-7
                    m=int(np.sum(z>=ref-1.e-8));p=(m+1-exact)/(len(z)+1-exact)
                    results.append(dict(key=key,tag=tag,block=block,group=k,stat=stat,trials=len(sel),n=len(z),exact=exact,
                        high=pair['template'],mask=pair['mask'],method=pair['method'],scenario=pair['scenario'],
                        ln=ref,ge=m,p=p,q95=np.quantile(z,.95),q99=np.quantile(z,.99),checksum=opts[0]['checksum']))
    save(root/'maxima.csv',results)
if __name__=='__main__':
    tag=sys.argv[1]
    if sys.argv[2]=='reduce':group(tag)
    else:run(tag,int(os.environ['SLURM_ARRAY_TASK_ID']),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
