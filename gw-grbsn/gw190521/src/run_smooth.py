"""Model-by-model predictive calculation. Data, filters and cached numerical proposals in data/."""
from prediction import *
import argparse,time
from scipy.special import softmax
MODELS=FIXED+['pspl','unrelated','decay','fspl','gaussian','thin_pi','shock','decay_dust','tdelike']
CORE=['pspl','unrelated','decay']
ROBUST=['difference','catalog','field','rough','matern','prior','long','rapid','broad','color','mixed','loose']
def score_set(ev,name,d,include=True):
    for label,span in [('nominal',0.),('G20',.2),('G50',.5)]:
        if span and not include:continue
        r,comp,a,v=score(ev,name,d,case=label,span=span,detail=(span==0 or (label=='G50' and name in CORE+['binary'])),order=16)
        yield r,comp
    if include and name in ['pspl','fspl','binary']:
        yield score(ev,name,d,case='bright',lo=.55,detail=True)[:2]
        yield score(ev,name,d,case='src_half',mode='src_half')[:2]
        if name!='binary':
            yield score(ev,name,d,case='peak_half',mode='peak',detail=True)[:2]
            alt=dict(d)
            alt['offset']=d['offset']+np.log(d['u0']*np.log(1.5/.02)/(1.5-.02))
            yield score(ev,name,alt,case='uniform_u',detail=True)[:2]
            # For a like-for-like local timing and impact prior. Retain 0.02 lower bound.
            te=d['tE']; pk=d['peak']
            mask=(te>=6)&(te<=160)&(d['u0']<1.3)&(abs(pk-44.)<1.4*te)
            alt['offset']=alt['offset']-np.log(te)
            yield score(ev,name,alt,case='local',mask=mask,detail=True)[:2]
def run(which):
    primary=which=='base'
    out=[];profiles=[]
    start=time.perf_counter()
    for j,scene in enumerate(['base'] if primary else ROBUST):
        ev=Event(scene)
        for i,name in enumerate(MODELS if primary else CORE):
            power=12 if primary else 11
            blocks=8 if primary else 4
            if name=='thin_pi':power=13
            d=smooth(ev,name,power,blocks,seed=321310+7999*i+312643*j)
            if primary:
                np.savez_compressed(ROOT/'tmp'/('stats_'+name+'.npz'),**d)
            for r,comp in score_set(ev,name,d,primary):
                out.append(r)
                if primary and r['case']=='nominal':
                    profiles.extend(density(name,r['case'],comp))
                if r['case']=='nominal':
                    print(scene,name,'median %.2f tail %.3g logp %.3f ESS %.0f/%.0f span %.3f elapsed %.1f'%
                        (r['median'],r['tail'],r['logp'],r['ess_train'],r['ess_joint'],r['max_replica']-r['min_replica'],time.perf_counter()-start),flush=True)
            write('smooth_'+which+'.csv',out)
    if primary:write('density_smooth.csv',profiles)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('section',choices=['base','stress'])
    run(p.parse_args().section)
