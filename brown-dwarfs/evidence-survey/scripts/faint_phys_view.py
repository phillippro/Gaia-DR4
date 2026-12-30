"""Unconstrained and physical amplitudes, standalone and conditional on A.

Ages and photometry give scale checks. Model grid ranges have no
posterior weights. They are not calibrated confidence limits.
"""
from bright_view import *

def physical():
    d=stack(prefix+'pF27/phys*csv')
    assert len(d)==8*8*14
    o=[]
    for ix,g in labels(d,'key mode harm period MB law'):
        r=dict(**ix,**qa(g))
        assert r['reps']==8
        stats(r,g,'pi n dof span selected near')
        quant(r,g,'mass axis e')
        r.update(logz=avg(g,'logz'),spread=spread(g,'logz'),sd=rms(g,'logz'),test=max(floats(g,'test')))
        r['BF']=exp(r['logz'])
        assert max(r['rule'],r['test'],r['check'])<1.e-6
        if r['period']=='wide':
            p=r['selected'];s=r['span']
            r['prior_near']=log((1./p+1./s)/(1./p-1./s))/log(30.)
            v=logavg([float(t['logz'])+log(float(t['near']))for t in g])-r['logz']
            r['posterior_near']=exp(v)
            r['odds_near']=expm1(-log(r['prior_near']))/expm1(-v)
        r['caution']=int(r['peak']>.03 or r['sd']>.06 or r['least_ess']<200)
        o.append(r)
    summary('hd164507_physical',o)
    g=stack(prefix+'gF27/gauss*csv')
    assert len(g)==len(group(g,'mode harm scale'))==24
    assert max(floats(g,'num_err'))<.0001 and max(floats(g,'test'))<1.e-7
    summary('hd164507_angular',g)

def unique(g,keys):
    # A constant geomspace can return both 4.5 and 4.500000000000001.
    d={}
    for v in g:
        i=round(float(v['age']),9)
        if i in d:
            a=d[i]
            for k in keys.split():
                assert (not v.get(k) and not a.get(k))or abs(float(v[k])-float(a[k]))<1.e-7
        d[i]=v
    return list(d.values())
def grids():
    p='cold/bol/benchmark/'
    a=stack(p+'single_*csv');b=stack(p+'double_*csv')
    assert len(group(a,'key grid dM'))==len(group(b,'key grid dM'))==42
    P,={float(x['P'])for x in b}
    out=[]
    for ix,g in labels(a,'key grid dM band'):
        g=unique(g,'inside best lo30 hi30 lo50 hi50')
        h=[t for t in g if int(t['inside'])]
        r=dict(**ix,n=len(g),in_grid=len(h),edge=len(g)-len(h))
        stats(r,g,'pi piB sep G J K Jerr Kerr lo hi')
        r['source_id']=g[0]['source_id']
        join(r,h,'best T lum delta')
        join(r,g,'lo30 hi30 lo50 hi50',(min,max),('min','max'))
        r['epochs50']=len(floats(g,'lo50'))
        if r.get('lo50_min'):
            m=r['lo50_min'];r['P']=P
            r['dark13']=r['pi']*13./(m+13.)*((m+13.)/1047.35*(P/365.25)**2)**(1./3.)
        out.append(r)
    assert len(out)==126
    summary('benchmark_bands',out)
    out=[]
    for ix,g in labels(b,'key grid dM bands tolerance shift'):
        g=unique(g,'n alpha m1 m2 frac')
        h=[x for x in g if int(x['n'])]
        r=dict(**ix,ages=len(g),ages_with_pairs=len(h),P=P)
        stats(r,g,'pi G J K lo hi')
        if h:
            x=max(h,key=lambda u:float(u['alpha']))
            r.update({k:float(x[k]) for k in ('age','m1','m2','frac','totalG','totalK','alpha','alpha300')})
            r.update(dark_binary_max=max(floats(h,'binary_upper')),all_m1_min=min(floats(h,'m1_lo')),
                     all_m1_max=max(floats(h,'m1_hi')))
            dark=max(floats(h,'satellite_upper'))
            if dark>0.:r['dark13_on_pair_grid']=dark
            assert r['alpha']>=0. and r['age']<=r['hi']+1.e-8 and r['age']>=r['lo']-1.e-8
        out.append(r)
    assert len(out)==378
    summary('benchmark_pairs',out)
    out=[]
    for ix,g in labels(read('results/benchmark_bands.csv'),'key grid dM'):
        k=ix['key']
        h=[t for t in read('results/benchmark_pairs.csv')if all(t[y]==v for y,v in ix.items())and t.get('alpha')]
        r=dict(**ix,in_grid=sum(floats(g,'in_grid')),edges=sum(floats(g,'edge')))
        stats(r,g,'pi lo hi')
        if floats(g,'best_lo'):r.update(single_lo=min(floats(g,'best_lo')),single_hi=max(floats(g,'best_hi')))
        if floats(g,'dark13'):r.update(dark13=max(floats(g,'dark13')))
        for label,test in [('all',lambda x:True),('GJK',lambda x:x['bands']=='GJK'),
                           ('strict',lambda x:x['bands']=='GJK'and float(x['tolerance'])==.3 and float(x['shift'])==0.)]:
            v=[t for t in h if test(t)]
            if v:
                w=max(v,key=lambda a:float(a['alpha']))
                for a in 'alpha m1 m2 age frac'.split():r[label+'_'+a]=w[a]
        out.append(r)
    summary('benchmark_masses',out)

def joint():
    d=stack(prefix+'massFull/*csv')
    assert len({r['seed']for r in d})==58
    o=[];out=[]
    for ix,g in labels(d,'key case band MB scan prior'):
        z=group(g,'extra_A')
        assert len(g)in(8,12)and {r['seed']for r in z['0',]}=={r['seed']for r in z['1',]}
        zz={}
        for (m,),v in sorted(z.items()):
            r=dict(**ix,extra_A=m,**qa(v))
            seedL=floats(v,'Z_A')if m=='1'else [0.]*len(v)
            n=[l+float(q['base'])for l,q in zip(seedL,v)]
            b=[l+float(q['logz'])for l,q in zip(n,v)]
            zz[m]=logavg(n),logavg(b)
            stats(r,v,'acc acc0 clock prior_in_band posterior_in_band prob_gt_5')
            quant(r,v,'m alpha e Ptcb')
            assert r['qr']<2.e-5
            r.update(anchor_min=min(floats(v,'anchor_new')),Z_ref=zz[m][0],Z_alt=zz[m][1],
                     logz=zz[m][1]-zz[m][0],sd=rms(v,'logz'),span=spread(v,'logz'),max_half=max(floats(v,'halves')))
            r['caution']=int(r['peak']>.03 or r['sd']>.06 or r['least_ess']<200 or r['anchor_min']<100)
            out.append(r)
        nil,B=zz['0'];A,AB=zz['1']
        o.append(dict(**ix,A=A-nil,B=B-nil,AB=AB-nil,after_A=AB-A,
               coupled=AB-A-(B-nil),average=lse([AB,B])-lse([nil,A]),max_sd=max(r['sd']for r in out[-2:]),
               caution=max(r['caution']for r in out[-2:])))
    summary('benchmark_joint_detail',out)
    summary('benchmark_joint',o)
if __name__=='__main__':
    physical();grids()
    if '--grid'not in sys.argv:joint()
