"""Stellar held-out predictions with an additional blind Keplerian.

On each fold compare log(Z_full/Z_train) in the two models. Average
integrals before calculating differences. Retain the dependence of all
five fold scores on the *same* integral for the full sample when deriving
a numerical standard error by leaving out each of six scramble groups.
These errors say nothing about sampling error in the actual observations.
"""
from bright_view import *
MODELS='check check_gp check_valid_hk_gp check_valid_jointlines'.split()
DESIGNS=['night','interval']
SETS=['all']+[d+str(i) for d in DESIGNS for i in range(5)]
LAWS=['all','rayleigh','chosen']
UNK=['A','AT']
def pool(rows):
    # Independent runs can use different powers of two. Combine with
    # their actual sample counts. Densities are exact proposal ratios.
    N=sum(int(r['N'])for r in rows)
    a=[float(r['Z'])+log(int(r['N']))for r in rows]
    z=lse(a);w=[exp(x-z) for x in a]
    t=dict(Z=z-log(N),ess=1./sum(x*x/float(r['ess'])for x,r in zip(w,rows)),
        peak=max(x*float(r['peak'])for x,r in zip(w,rows)),N=N)
    for key in ('feature','window','p91','p26'):
        if rows[0].get(key):t[key]=sum(x*float(r[key])for x,r in zip(w,rows))
    return t
def quality(g):
    rec=pool(g)
    rep=group(g,'rep')
    assert sorted(rep)==[(str(i),)for i in range(6)]
    v=[pool(rep[k])for k in sorted(rep)]
    assert len({r['N']for r in v})==1
    rec.update(n=g[0]['n'],reps=len(v),min_ess=min(s['ess']for s in v),
       max_single=max(s['peak']for s in v),Z_sd=stdev(s['Z']for s in v),
       Z_span=spread(v,'Z'),half=max(floats(g,'halves')))
    assert len(set(r['seed']for r in g))==len(g)
    for key in ('rule','qr','analytic','velocity','smear','zero','original_error'):
        a=floats(g,key)
        if not a:continue
        rec[key]=max(a)
        if key!='original_error':assert max(a)<2.e-5,(key,max(a))
    rec['caution']=int(rec['ess']<500 or rec['peak']>.02 or rec['Z_sd']>.10)
    if g[0]['term'] in UNK:
        stats(rec,g,'mode_P mode_fraction')
        quant(rec,g,'ecc K kt per')
    return rec,[s['Z']for s in v]
def relation(z,name):
    if name=='T':return z['T']-z['null']
    if name=='aux':return z['aux']-z['null']
    if name=='A':return z['A']-z['null']
    if name=='AT_T':return z['AT']-z['T']
    if name=='AT_A':return z['AT']-z['A']
    if name=='AT':return z['AT']-z['null']
    if name=='mix_A':return lse([z['A'],z['AT']])-lse([z['null'],z['T']])
    if name=='mix_T':return lse([z['T'],z['AT']])-lse([z['null'],z['A']])
    raise ValueError(name)
def scores(v):
    loo=[v[0]]+list(v[1:]);others=loo[1:]
    return dict(gain=v[0],mcse=sqrt(5./6.*sum((x-mean(others))**2 for x in others)),
        loo_min=min(others),loo_max=max(others))
def reduce():
    primary=stack(prefix+'predFinal/fit_*.csv')
    adapt=stack(prefix+'adFull/fit_*.csv')
    more=stack(prefix+'adExtra*/fit_*.csv')
    old=stack(prefix+'adBase/fit_*.csv')
    names=['null','aux','T','A','AT']
    data={'analytic':primary,'adaptive':adapt+more}
    assert len(primary)==4*11*6*9 and len(old)==4*11*6
    assert len(adapt)==4*11*6*6
    for sub in (primary,adapt,old):
        assert {r['case']for r in sub}==set(MODELS)and {r['fold']for r in sub}==set(SETS)
    charts={ (z['model'],z['kind']+z['fold']):z for z in read('results/hip54597_vel_folds.csv') if z['kind']in DESIGNS }
    joint={z['case']:z for z in read('results/hip54597_four.csv') if z['band']=='wide'and z['kind']=='main'}
    integ=[];curves=[];report=[];complete=[];check=[];meta={};bank={}
    for method,rows in data.items():
        for ix,g in labels(rows,'case fold term law'):
            a,b=quality(g)
            k=tuple(ix[c]for c in ['case','fold','term','law'])
            z=dict(**ix,method=method,**a)
            meta[(method,)+k]=z
            # Generate the six paired deletions of one scramble group.
            out=[a['Z']]+[logavg([y for j,y in enumerate(b)if j!=i])for i in range(6)]
            bank[(method,)+k]=out;integ.append(z)
    for case in MODELS:
        for law in LAWS:
            def key(fold,k,baseline=False):
                m='adaptive'if k in UNK and not baseline else 'analytic'
                return (m,case,fold,k,law if k in UNK else 'all')
            def compute(fold,tag,old=False):
                return [relation({m:bank[key(fold,m,old)][r]for m in names},tag)for r in range(7)]
            for f in SETS:
                for k in UNK:
                    a,b=[meta[key(f,k,o)]for o in (True,False)]
                    err=a['Z']-b['Z']
                    check.append(dict(case=case,law=law,fold=f,term=k,analytic_minus_adaptive=err,
                       analytic_ess=a['ess'],adaptive_ess=b['ess'],analytic_peak=a['peak'],adaptive_peak=b['peak'],
                       analytic_sd=a['Z_sd'],adaptive_sd=b['Z_sd'],analytic_flag=a['caution'],adaptive_flag=b['caution']))
            for name in (['T','aux']if law=='all'else [])+['A','AT_T','AT_A','AT','mix_A','mix_T']:
                full=compute('all',name)
                b=dict(case=case,law=law,contrast=name)
                s=dict(**b,**scores(full),analytic=compute('all',name,True)[0])
                if law=='all'and name in ['A','T','AT_T','AT_A']:
                    s.update(joint=float(joint[case][name]),rv_minus_joint=full[0]-float(joint[case][name]))
                complete.append(s)
                for fold in DESIGNS:
                    table=[];all_cases=[]
                    for j in range(5):
                        num=fold+str(j)
                        h=charts[case,num]
                        n=int(h['n'])
                        assert int(meta[key('all','null')]['n'])-int(meta[key(num,'null')]['n'])==n
                        fit=compute(num,name);diff=[x-y for x,y in zip(full,fit)]
                        pick={'A':['A'],'AT_T':['AT'],'T':['T'],'aux':['aux']}.get(name,UNK)
                        notes=[meta[key(f,k)]for f in ['all',num]for k in pick]
                        q=dict(**b,kind=fold,fold=j,n=n,nights=int(h['nights']),full=full[0],
                            training=fit[0],**scores(diff),analytic=s['analytic']-compute(num,name,True)[0],
                            min_ess=min(r['ess']for r in notes),max_weight=max(r['peak']for r in notes),
                            caution=max(r['caution']for r in notes))
                        if name=='T':
                            q['replication']=q['gain']-float(h['gain'])
                            assert abs(q['replication'])<.065,q
                        for k in pick:
                            if k in UNK:
                                m=meta[key(num,k)]
                                for field in ('feature','window','p91','mode_P'):
                                    q[k+'_'+field]=m[field]
                        table.append(q);all_cases.append(diff)
                    assert sum(z['n']for z in table)==150 and sum(z['nights'] for z in table)==127
                    dd=[sum(r)for r in zip(*all_cases)]
                    z=dict(**b,kind=fold,n=150,nights=127,full=full[0],**scores(dd),
                        smallest=min(r['gain']for r in table),largest=max(r['gain']for r in table),
                        wins=sum(r['gain']>0. for r in table),analytic=sum(r['analytic']for r in table),
                        min_ess=min(r['min_ess']for r in table),max_weight=max(r['max_weight']for r in table),
                        caution=sum(r['caution']for r in table))
                    curves.extend(table);report.append(z)
    assert len(curves)==800
    for prefix0,src in [('integrals',integ),('scores',report),('folds',curves),('full',complete),('crosscheck',check)]:
        summary('hip54597_predict_'+prefix0,src)
if __name__=='__main__':reduce()
