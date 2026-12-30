"""Empirical images of known neighbouring lights on A.

Use external profiles matched to the window class. Fit the centroid-free
and absolute reductions separately. Treat the catalogue geometry as an
initial estimate only. It comes from the same data.
"""
from psf_sky import *
KEY={'a23':'A34','a30':'B33'}
INIT={'a23':(321.,-64.,5.53,-8.24,.0187),'a30':(190.,144.,-4.22,-11.19,.36)}
def dataset(key,method,seed='nominal'):
    proxy=KEY[key];source='epQuiet'if method[0]=='q'else 'epMain'
    u=load(source,proxy,method.removeprefix('q'),key=key)
    q=get(key)
    m=(q.flag==0)&(q.nac==(12 if key=='a23'else 1))
    assert np.array_equal(u.ids,q.tid[m])and np.max(abs(u.y-q.y[m]))<1.e-5
    q=restrict(q,m)
    a,b,c,d,r=INIT[key]
    if seed=='still':c=d=0.
    elif seed=='near':a*=.81;b*=.81;r*=1.6;c=d=0.
    elif seed=='tilt':a,b=a*.91+b*.175,b*.91-a*.175;r*=.7;c=d=0.
    elif seed!='nominal':raise ValueError(seed)
    u.shape_seed=(a,b,c,d,r)
    return u,q
def run_host(tag,key,method,model,split,seed):
    u,q=dataset(key,method,seed)
    stem=f'{key}_{method}_{model}_{split}_{seed}'
    out=WIN/tag;out.mkdir(exist_ok=True)
    label=dict(tag=tag,target=key,optics=KEY[key],method=method,model=model,train=split,seed=seed)
    keep=subset(u,split)
    test=~keep
    print(label,flush=True)
    if 'cell'in model:
        a=Absolute(u,q,model,split)
        p=a.fit()
        num=a.verify_absolute(p)
        data,cov=describe_sky(a,p)
        if split=='full':
            np.savez_compressed(out/('abs_'+stem+'.npz'),p=p,cov=cov,tid=a.obs.tid,tag=a.tag,weight=a.score,chi=a.chi)
    else:
        a=Shape(u,model,keep)
        p=a.fit()
        data=describe(a,p)
        num=0.
    b,g=a.verify(p)
    common=dict(**label,check=b,derivative=g,numeric=num,**data)
    stats=[dict(**common,sample='fit',**metrics(a,p))]
    # Disjoint physical strips have no trained absolute zero point.
    # Compare their two training solutions, never their absolute losses.
    if test.any()and not('cell'in model and split in ('low','high')):
        if 'cell'in model:
            ok=consistent(q)&test
            t=Absolute(u,q,model,test,existing=True)
            assert t.tag==a.tag and np.array_equal(u.ids[ok],t.ids)
        else:t=Shape(u,model,test)
        assert t.num==a.num
        t.residual(p)
        stats.append(dict(**common,sample='test',**metrics(t,p)))
        z=[]
        for i in np.unique(t.ids):
            ix=t.ids==i
            z.append(dict(**label,tid=i,day=np.mean(t.Z[ix,4]),n=sum(ix),test_loss=sum(t.score[ix])))
        save(out/('test_'+stem+'.csv'),z)
    save(out/('fit_'+stem+'.csv'),stats)
    for x in stats:print(x['sample'],*[x[k]for k in 'n visits status loss sep_mid pa_mid ratio vE vN fail'.split()],flush=True)
if __name__=='__main__':
    tag,codes,methods,models,splits,seeds=sys.argv[1:7]
    arr=list(product(*(x.split(',')for x in (codes,methods,models,splits,seeds))))
    run_host(tag,*arr[int(os.getenv('SLURM_ARRAY_TASK_ID',0))])
