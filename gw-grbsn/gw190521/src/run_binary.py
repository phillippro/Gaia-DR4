"""Analysis of independent binary-lens runs, preserving training, holdout and post-visit roles."""
from prediction import *
from binaries import physical,alpha,mag,profiles
from feasible import feasible,bound_w,prob_leq
from run_smooth import score_set
from refine import gap_grid
import argparse,time
SETS={'base':[651,652,653,654], 'wide':[781,782,783]}
def load(family,keys):
    data=[]
    for seed in keys:
        path=RES/f'curves_{family}_{seed}.npz'
        with np.load(path) as f:
            dd={k:f[k] for k in ['x','ll','baseline','coarse','ratio','ratio2','ratio4','maxobs','where','delta','parent']}
            dd.update(block=np.full(len(dd['x']),seed),offset=float(f['lnz'])-dd['coarse'])
            data.append(dd)
    return {k:np.concatenate([d[k] for d in data]) for k in data[0]}
def stats(ev,d,wide=False):
    base=d['baseline']
    if ev.case in ('difference','catalog'):
        e0=Event()
        ids={id:i for i,id in enumerate(e0.ids)}
        idx=np.array([ids[id] for id in ev.ids])
        assert max(abs(ev.t-e0.t[idx]))<.001
        base=base[:,idx]
    x=d['x']
    p=physical(x,wide)
    nd=Nodes(ev)
    c=alpha(x)
    sed=spectrum(c)
    parts=[]
    for j in range(0,len(x),512):
        h=base[j:j+512]*sed[j:j+512,nd.bi]
        parts.append(sufficient(nd,h))
    stat={k:np.concatenate([a[k] for a in parts]) for k in parts[0]}
    stat.update(cap=np.full(len(x),1.10),offset=d['offset'],colour=c,green=sed[:,3],
       tE=np.exp(p[:,5]),s=np.exp(p[:,0]),q=np.exp(p[:,1]),rho=np.exp(p[:,4]),
       t0=p[:,6],u0=p[:,2],duration=np.exp(p[:,4]+p[:,5]),block=d['block'])
    if ev.case=='base':
        val=posterior(ev,stat)[0]
        assert np.max(abs(val-d['ll']))<1e-5
    return stat
def mass_table(ev,d,stat,name):
    output=[]
    for subset in [None]+list(np.unique(stat['block'])):
        sel=np.ones(len(d['ll']),bool) if subset is None else stat['block']==subset
        foo=selection(stat,sel)
        for stage in ['train','joint']:
            w,m,s=bound_w(foo,ev,stage)
            def calc(k,level=1.5):return w@(d[k][sel]>=level)
            f=d['parent'][sel]+d['block'][sel]*10000
            _,inv=np.unique(f,return_inverse=True)
            a=np.bincount(inv,weights=w)
            out=dict(name=name,run=subset or 'all',stage=stage,n=len(w),ESS=ess(w),lineages=len(a),
                lineage_ESS=ess(a),largest=w.max(),largest_lineage=a.max(),
                gap_over=calc('ratio',1.),gap_1p25=calc('ratio',1.25),
                gap_1p5=calc('ratio'),gap_2=calc('ratio',2.),gap_1p5_halfgrid=calc('ratio2'),
                gap_1p5_quartergrid=calc('ratio4'),q_gt0p1=w@(foo['q']>.1),
                rho_gt0p24=w@(foo['rho']>.24),te_gt160=w@(foo['tE']>160),
                tiny=w@prob_leq(m,s,foo['cap'],.11),bright=w@(1-prob_leq(m,s,foo['cap'],.55)))
            for q in [.01,.025,.05,.10]:
                out['brighten_below_'+str(q)]=w@prob_leq(m,s,foo['cap'],q/d['maxobs'][sel])
            output.append(out)
    return output

def run(family,keys):
    wide=family=='wide'
    name='wide_binary' if wide else 'binary'
    d=load(family,keys)
    out=[];rep=[]
    clock=time.perf_counter()
    ev=Event('base')
    stat=stats(ev,d,wide)
    np.savez_compressed(ROOT/'tmp'/('stats_'+name+'.npz'),**stat)
    for j in keys:
        ix=stat['block']==j
        r,_,_,_=score(ev,name,stat,case=str(j),mask=ix,detail=True)
        rep.append(r)
        print(j,'logz %.4f logp %.4f tail %.5g ESS %.1f / %.1f q50 %.4f max weight %.3g'%
             (r['log_mean_weight'],r['logp'],r['tail'],r['ess_train'],r['ess_joint'],r['q_50'],r['max_joint']),flush=True)
    write('replicas_'+name+'.csv',rep)
    mass=mass_table(ev,d,stat,name)
    write('mass_'+name+'.csv',mass)
    print('gap training, joint',[(r['gap_1p5'],r['largest_lineage']) for r in mass[:2]],flush=True)
    rec,vel=feasible(stat,ev,name)
    write('physical_'+name+'.csv',rec);write('speeds_'+name+'.csv',vel)
    for r,comp in score_set(ev,name,stat):
        out.append(r)
        print(name,r['case'],r['median'],r['tail'],r['logp'],time.perf_counter()-clock,flush=True)
        if r['case']=='nominal':write('density_'+name+'.csv',density(name,'nominal',comp))
        write('predictions_'+name+'.csv',out)
    for label,mask in [('stellar_q',stat['q']>=.1),('small_q',stat['q']<.1),
            ('large_rho',stat['rho']>.24),('long',stat['tE']>160),('broad_mass',stat['q']>.01)]:
        if mask.sum()>=20:
            r=score(ev,name,stat,case=label,mask=mask)[0]
            out.append(r)
    alt=dict(stat)
    alt['offset']=stat['offset']+np.log(stat['q']*np.log(1/.002)/.998)
    out.append(score(ev,name,alt,case='flat_q',detail=True)[0])
    write('predictions_'+name+'.csv',out)
    tests=[]
    for scene in ['difference','catalog','rough','field','rapid','mixed','color','loose','broad','prior','matern','long']:
        other=Event(scene)
        st=stats(other,d,wide)
        r,_,a,v=score(other,name,st,detail=True)
        print('stress',scene,'ESS %.1f %.1f logp %.3f span %.3f'%(r['ess_train'],r['ess_joint'],r['logp'],r['max_replica']-r['min_replica']),flush=True)
        tests.append(r)
        write('stress_'+name+'.csv',tests)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('family',choices=list(SETS))
    a=p.parse_args()
    run(a.family,SETS[a.family])
