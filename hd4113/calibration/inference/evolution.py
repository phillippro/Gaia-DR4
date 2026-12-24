"""Two conditional experiments using the re-reduced imaging posterior."""
import argparse,json,sys,time
import numpy as np
from sensitivity import unthinned
from setup_fit import FITS,ROOT,OUTPUT,JD
from diagnostics import elements
sys.path.insert(0,str(ROOT/'dynamics'))
from secular import take,subset,scales
from fourth import check,fourth_parameters,integrate4

def fraction(flag,chain):
    rate=flag.mean()
    z=np.array([flag[chain==k].mean() for k in range(24)])
    return dict(n=int(flag.sum()),fraction=rate,mcse=z.std(ddof=1)/np.sqrt(len(z)))
def run(case='main',n=16800,workers=3):
    out=OUTPUT/'evolution'
    out.mkdir(exist_ok=True)
    p,_=unthinned(case,stride=20)
    d=elements(p.reshape(-1,p.shape[-1]),JD)
    d['chain']=np.repeat(np.arange(len(p)),p.shape[1])
    ix=subset(d,n,seed=4113)
    dm=take(d,ix)
    for mode in ['past','cold']:
        year=-1.e7 if mode=='past' else 1.e7
        path=out/(case+'_'+mode+'.npz')
        if path.is_file():continue
        local=dm.copy()
        if mode=='cold':local['e_b']=np.full(n,.01)
        params=fourth_parameters(local)
        test=check(take(local,np.arange(24)))
        t=time.monotonic()
        answers=[]
        for i in range(0,len(ix),1200):
            val=integrate4(params[i:i+1200],years=year,qstop=.03,tol=2.e-11,workers=workers)
            answers.append(val)
            print(case,mode,i+len(val['duration']),n,'elapsed',round(time.monotonic()-t,1),flush=True)
        result={k:np.concatenate([v[k] for v in answers]) for k in answers[0]}
        survival=result['duration']>=abs(year)-1.
        reached=result['emin']<.1 if mode=='past' else result['emax']>=.90
        f=lambda test:fraction(test,dm['chain'])
        report=dict(case=case,mode=mode,n=n,years=year,qstop=.03,tol=2.e-11,checks=test,
            elapsed_s=time.monotonic()-t,max_dH=max(result['max_dH']),max_dL=max(result['max_dL']),
            max_constraint=max(result['max_constraint']),reached=f(reached),
            reached_and_completed=f(reached&survival),censored=f(~survival),below_half=f(result['emin']<.5),
            q_min_or_max=np.quantile(result['emin'] if mode=='past' else result['emax'],[.16,.50,.84]).tolist())
        # Durations are positive elapsed times for either integration direction.
        assert result['duration'].min()>0 and survival.mean()>.01 and report['max_dH']<1e-6
        np.savez_compressed(path,indices=ix,chain=dm['chain'],**result)
        path.with_suffix('.json').write_text(json.dumps(report,indent=2,allow_nan=False,default=lambda v:v.tolist())+'\n')
        print('result',report,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',default='main');p.add_argument('--n',type=int,default=16800)
    p.add_argument('--workers',type=int,default=3);run(**vars(p.parse_args()))
