"""Prospective, small, pre-specified velocity contrasts for HD 206893 B.
All dates and examples come from earlier stages. Fit no model to future noise.
"""
import itertools,math,sys
from host_summary import D,H,R,read,table
import numpy as np
from scipy.special import ndtr
from scipy.optimize import brentq
def dates():
    return [r for r in read(D/'inputs/sum_extended.csv')if r['hd']=='206893'and r['program']=='mix3'][:11]
def setups():
    q=dates()
    times=np.array([float(r['bmjd'])for r in q])
    seasons=np.array([int(r['season'])for r in q]);assert list(seasons)==[1]*6+[2]*5
    src=read(R/'example_spectra.csv')
    a=[int(r['job'])for r in src if r['model']in ('A','0')and r['retained']=='1']
    b=[int(r['job'])for r in read(R/'example_span.csv')if r['job']!='0'and r['clear_001']=='1']
    assert len(a)==9 and b==[21,24,47,49]
    v={(int(r['job']),r['date']):float(r['b_rv'])for r in read(H/'held_predictions.csv')}
    Y=np.array([[v[j,r['utc']]for r in q]for j in a+b])
    chosen=[]
    for order in (3,4):
        for idx in itertools.combinations(range(11),order):
            two=sum(i<6 for i in idx)
            w=np.zeros(11)
            if order==3:
                label='first' if two==3 else 'second'if two==0 else 'shared'
                i,j,k=idx
                f=(times[j]-times[i])/(times[k]-times[i])
                w[[i,j,k]]=[f-1,1.,-f]
            else:
                if two!=2:continue
                label='split'
                i,j,k,l=idx
                f=(times[j]-times[i])/(times[l]-times[k])
                w[[i,j,k,l]]=[-1.,1.,f,-f]
                w/=max(abs(w))
            assert abs(w.sum())<1.e-10 and abs(times@w)<1.e-8
            if label!='shared':assert abs((seasons==2)@w)<1.e-9
            total=np.linalg.norm(w);x=Y@w
            worst=np.min(abs(x[:9,None]-x[None,9:]))/total
            chosen.append(dict(design=label,indices=idx,w=w,z=x,worst=float(worst),noise=total,season=float(w[6:].sum())))
    assert len(chosen)==315
    def rows(label):return [p for p in chosen if p['design']==label]
    def select(pool):return max(pool,key=lambda r:r['worst'])
    configs={k:select(rows(k))for k in ('first','second','shared','split')}
    assert all(len(rows(tag))==n for tag,n in [('first',20),('second',10),('shared',135),('split',150)])
    # Choose three dates per season in advance. After one unavailable
    # date select a survivor by the frozen rule, independent of velocities.
    robust=[]
    for first,second in itertools.product(itertools.combinations(range(6),3),itertools.combinations(range(6,11),3)):
        whole=first+second
        possible=[r for r in rows('split')if set(r['indices']).issubset(whole)]
        plans={k:select([r for r in possible if k not in r['indices']])for k in whole}
        robust.append((min(r['worst']for r in plans.values()),whole,plans,select(possible)))
    assert len(robust)==200
    value,pack,plans,all6=max(robust,key=lambda s:s[0])
    configs['complete']=all6
    for k,plan in plans.items():configs['omit_'+str(k+1)]=plan
    return configs,chosen,a,b,times,pack
def angle_info(write,b):
    out=[]
    for j in b+[13]:
        r,=read(H/('example_'+str(j)+'.csv'))
        for key,z in [('A',16),('B',23)]:
            p,mu,e,ci,O,w,M=[float(r['N_x'+str(k)])for k in range(z,z+7)]
            P=math.exp(p)
            total=float(r['N_ma']) if key=='A'else float(r['N_mb'])/1047.35
            frac=math.exp(mu)/(total*1047.35) if key=='A'else math.exp(mu)
            relative=(total*(P/365.25)**2)**(1./3.)
            a=relative*frac
            K=math.tau*149597870700.*a/(P*86400.)*math.sqrt((1.-ci**2)/(1.-e*e))
            assert math.isclose(frac*total*1047.35,float(r['mass_'+key.lower()]),rel_tol=1.e-9)
            out.append(dict(example=j,side=key,days=P,mass=frac*total*1047.35,e=e,
                  i_deg=math.degrees(math.acos(ci)),mean_deg=math.degrees(M),separation_au=relative,
                  reflex_uas=1000.*a*float(r['N_plx']),K_mps=K))
    table('rv_example_scale',out,write)
def describe(write):
    cfg,allchoices,a,b,t,pack=setups()
    angle_info(write,b)
    schedules=[];terms=[]
    keys=dates()
    for name,r in cfg.items():
        z=r['z'];signal=z[9:]
        schedules.append(dict(name=name,visits=' '.join(str(i+1)for i in r['indices']),
             included=' '.join(str(p+1)for p in pack) if name=='complete'or name.startswith('omit_')else '',
             lo=min(z[:9]),hi=max(z[:9]),**{'case'+str(k):y for k,y in zip(b,signal)},
             scale=r['noise'],separation100=r['worst']/100.,offset=r['season']))
        for j in r['indices']:
            d=keys[j]
            terms.append(dict(name=name,visit=j+1,utc=d['utc'],bmjd=d['bmjd'],min_alt=d['min_alt'],
                   max_sun=d['max_sun'],season=d['season'],coefficient=r['w'][j]))
    ranks=[dict(kind=v['design'],visits=' '.join(str(i+1)for i in v['indices']),
           separation100=v['worst']/100.,selected=int(cfg[v['design']]is v))for v in allchoices]
    table('rv_short_ranks',ranks,write)
    table('rv_short_designs',schedules,write)
    table('rv_short_dates',terms,write)
    print('Short programs',len(allchoices),'triples and quartets',len(cfg),'selected settings')
    return cfg,a,b,t
def propagated(t,write):
    logs=[];cloud={}
    for j in range(8):
        with np.load(H/f'rv_run_{j}.npz',allow_pickle=False)as z:
            assert int(z['task'])==j and len(z['index'])==2048 and np.max(abs(z['epochs']-t))<1.e-9
            valid=np.isfinite(z['direct']).all(1)
            assert valid.sum()>.99*2048 and np.max(z['check'])<1.e-4
            assert z['states'].shape==(8,16+7*(j%2))
            for key in ('direct','kepler'):
                cloud[j,key]=z[key][valid]
            delta=np.max(abs(cloud[j,'direct']-cloud[j,'kepler']),axis=1)
            logs.append(dict(job=j,model='A'if j%2 else '0',folder=str(z['folder']),runs=int(z['walkers']),
                     posterior_ess=float(z['ess']),seed=int(z['seed']),n=len(valid),ok=int(valid.sum()),
                     distinct=len(set(z['index'][valid])),tolerance=max(z['check']),
                     median_change=np.median(delta),p99_change=np.quantile(delta,.99),max_change=max(delta)))
    table('rv_short_cloud',logs,write)
    return cloud
def build(write=False):
    cfg,a,b,t=describe(write)
    if '--dates'in sys.argv:return
    bank=propagated(t,write)
    cal=(0,1,4,5);test=(2,3,6,7)
    raw=[];summary=[]
    for name,r in cfg.items():
        signals=r['z'][9:]
        pred={k:X@r['w']for k,X in bank.items()}
        for sigma in (30.,50.,75.,100.,125.,150.,200.,300.,500.):
            width=sigma*r['noise']
            def threshold(values,q):
                lo,hi=min(values)-9.*width,max(values)+9.*width
                return brentq(lambda z:np.mean(ndtr((z-values)/width))-q,lo,hi)
            L=min(threshold(pred[j,'direct'],.005)for j in cal)
            U=max(threshold(pred[j,'direct'],.995)for j in cal)
            def outside(z,sd=width):
                return ndtr((L-z)/sd)+ndtr((z-U)/sd)
            tail={k:float(outside(u).mean())for k,u in pred.items()}
            assert max(tail[j,'direct']for j in cal)<.0100001
            power=outside(signals)
            shift=abs(r['season'])*100.
            def plus(z):return outside(z,np.hypot(width,shift))
            for (j,key),x in pred.items():
                raw.append(dict(name=name,sigma=sigma,group='train' if j in cal else 'test',task=j,method=key,
                            q005=np.quantile(x,.005),median=np.median(x),q995=np.quantile(x,.995),L=L,U=U,
                            null=tail[j,key],offset100=plus(x).mean()))
            breakdown={'p'+str(j):float(q)for j,q in zip(b,power)}
            summary.append(dict(name=name,sigma=sigma,sd=width,L=L,U=U,
                         train=max(tail[j,'direct']for j in cal),test=max(tail[j,'direct']for j in test),
                         Kmax=max(tail[j,'kepler']for j in test),exact_max=max(outside(r['z'][:9])),
                         **breakdown,least=min(power),best=max(power),
                         extra_offset=max(plus(pred[j,'direct']).mean()for j in test),
                         least_with_offset=min(plus(signals))))
    table('rv_short_power',summary,write)
    table('rv_short_tests',raw,write)
    print('Independent posterior groups',len(bank)//2,'power and false-alarm checks',len(summary),len(raw))
if __name__=='__main__':build('--write'in sys.argv)
