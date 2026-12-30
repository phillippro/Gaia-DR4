"""Numerical audit of four-way paired fits. AB/A follows A after
independent tempering. The two B ratios are measured directly even when
the log integral for A converges slowly. Ranges express repeatability.
"""
from robust_summary import *
from statistics import stdev,mean
EDGES={'A0':(0,1),'B0':(0,2),'AB_B':(2,3),'AB_A':(1,3)}
reps=dict(fresh=dict(j15=6,cir=6,hy=6),incl=dict(bc=9,inner=9),
          focus=dict(j15=12,cir=6,hy=6,bc=9,inner=9,faint=9))
base=dict(j15='fresh',cir='fresh',hy='fresh',bc='incl',inner='incl',faint='incl')
def previous(k,case):
    if k=='faint':return {}
    t={'j15':'paired_odds','hy':'contrast_summary','cir':'anchor_summary'}.get(k,'matched_hd89744')
    r,=[r for r in read('results/'+t+'.csv')if r['case']==case]
    x={}
    for edge in EDGES:
        col='BF_'+edge if k=='j15' else edge
        if k=='hy' and edge in ['B0','AB_A']:col='broad_'+edge
        x[edge]=float(r[col])
    return x
def verify(r):
    g,h=EDGES[r['edge']];assert [g,h]==[int(r[k]) for k in ('g','h')]
    a=r['run']+'_'+r['key']+'_'+r['edge']+'_'+r['rep']
    rows=read('paired/renewal/level_'+a+'.csv')
    count=int(r['n'])
    assert len(rows)==int(r['steps'])>0 and int(r['moves'])>=32
    assert 0.<float(r['coverage'])<=1. and 0.<float(r['retained'])<=1.
    assert max(float(r[k])for k in ['err0','err','inv'])<.00003
    value=log(float(r['retained']))
    assert abs(value-float(r['enter']))<1.e-10
    prev=0.
    for i,s in enumerate(rows,1):
        assert r['seed']==s['seed'] and i==int(s['stage'])
        assert float(s['t0'])==prev and prev<float(s['t1'])<=1.
        assert .79999*count<=float(s['ess'])<=1.00001*count
        prev=float(s['t1']);value+=float(s['add'])
        assert abs(value-float(s['ln']))<1.e-9
        assert 0.<float(s['peak'])<=1. and 1.-1.e-9<=float(s['groups'])<=int(s['parents'])+.0001
        assert all(0.<=float(v)<=1. for k,v in s.items()if k.startswith('acc_') and v!='')
    assert prev==1. and rows[-1]['groups']==r['groups'] and rows[-1]['peak']==r['peak']
    value-=log(float(r['coverage']))
    assert abs(value-float(r['ln']))<1.e-9 and abs(value-log(float(r['BF'])))<1.e-9
    if r['edge']!='AB_A':
        assert r['source']=='old' and float(r['ln_start'])==0.
    return dict(run=r['run'],key=r['key'],edge=r['edge'],rep=r['rep'],seed=r['seed'],ln=value,
         max_sweep=max(float(s['peak']) for s in rows),diff=abs(value-float(r['ln'])),check=float(r['err0']),
         groups=float(r['groups']),peak=float(r['peak']),moves=int(r['moves']),particles=count,
         levels=len(rows),start_support=float(r['retained']),end_support=float(r['coverage']))
def distribution(g):
    z={}
    join(z,g,'ln BF peak groups bar overlap steps coverage retained')
    x=floats(g,'ln')
    z.update(sd=stdev(x) if len(x)>1 else None,spread=max(x)-min(x),log_mean=lse(x)-log(len(x)))
    z['half_gap']=abs(median(x[::2])-median(x[1::2]))if len(x)>1 else None
    z['proposal_gap']=max(median(floats(a,'ln'))for a in group(g,'kind').values())-min(median(floats(a,'ln'))for a in group(g,'kind').values())
    z['max_bar_gap']=max(abs(float(r['ln'])-float(r['bar'])) for r in g)
    z['few']=sum(float(r['peak'])>.05 or float(r['groups'])<100 for r in g)
    z['warning']=int(z['few']>0 or z['spread']>.2)
    return z
def main(part):
    want=defaultdict(set)
    for run,sets in reps.items():
        for k,n in sets.items():
            for e in EDGES:
                if run=='focus' and e=='B0':continue
                want[run,k,e].update(range(n))
    checks=stack('paired/renewal/check_*_pi.csv');assert len(checks)==20
    for r in checks:
        assert int(r['n'])>=256 and max(float(r[q]) for q in ['saved','ell','derived','param','savedp'])<.00004
    probes=stack('paired/renewal/proposal_*.csv')
    if not part:assert len(probes)==18 and max(floats(probes,'q998'))<.001
    rows=sum((stack('paired/renewal/end_'+key+'_*.csv')for key in reps),[])
    assert len(rows)==len({int(r['seed'])for r in rows})
    assert all(int(r['n'])>=8192 for r in rows)
    level=[verify(r)for r in rows]
    aa=group(rows,'run key edge')
    assert aa.keys()<=want.keys()
    for key,n in want.items():
        v=aa.get(key,[])
        assert len(v)==len({r['rep']for r in v}) and {int(r['rep']) for r in v}<=n
        if not part:assert len(v)==len(n),(key,len(v))
        for r in v:
            if key[2]=='AB_A':
                assert r['run']==r['source']
                y,=[x for x in aa[key[:2]+('A0',)]if x['rep']==r['rep']]
                assert abs(float(y['ln'])-float(r['ln_start']))<1.e-9
    edges=[];odds=[];marg=[];cycles=[]
    for run,k in sorted(group(rows,'run key')):
        case,={r['case'] for r in rows if r['run']==run and r['key']==k}
        original=previous(k,case)
        r=dict(key=k,case=case,run=run)
        z={};a={}
        for edge in EDGES:
            ref=(base[k],'bc' if k=='faint' else k,'B0')if run=='focus' and edge=='B0' else (run,k,edge)
            g=aa.get(ref,[])
            if not g:continue
            s=distribution(g)
            item=dict(run=run,key=k,case=case,edge=edge,reps=len(g),source_run=ref[0],source_key=ref[1],old=original.get(edge),**s)
            edges.append(item)
            val=z[edge]=s['ln_mid']
            r.update({edge:exp(val),'log_'+edge:val,'min_'+edge:s['BF_lo'],'max_'+edge:s['BF_hi'],
                      'old_'+edge:original.get(edge),'flag_'+edge:s['warning']})
            f=['PA50','mA50','qA50','KA50','alphaA50','A_pole5','A_pole15','A_pro','PB50','mB95','qB95','alphaB95','Pwide50','MA50','MB50',
               'Pb50','Pc50','mc50','radial','inside','mA_below_1','mA_below_013','sA50','sB50','starB']
            for mode in 'p53 p55 p172 p115 p110_120 p257 p240'.split():
                f.extend([mode]+[mode+'_'+c+str(v) for c in ('P','mass','f','axis')for v in (16,50,84)])
            marg.append(join(dict(key=k,run=run,case=case,edge=edge,n=len(g)),g,' '.join(f)))
            a[edge]={int(u['rep']):float(u['ln'])for u in g}
        if len(z)<4:continue
        diff=z['A0']+z['AB_A']-z['B0']-z['AB_B']
        r.update(closure=diff,BA=exp(z['B0']-z['A0']),BA_reverse=exp(z['AB_A']-z['AB_B']),
                 lower=min(r['B0'],r['AB_A']),upper=max(r['B0'],r['AB_A']),
                 cautious=int(any(r['flag_'+q]for q in z)or abs(diff)>.2))
        r['B_equal_prior']=(r['B0']+r['A0']*r['AB_A'])/(1.+r['A0'])
        for rep in set.intersection(*(set(g) for g in a.values())):
            t={e:v[rep]for e,v in a.items()}
            cycles.append(dict(run=run,key=k,rep=rep,**t,closure=t['A0']+t['AB_A']-t['B0']-t['AB_B']))
        odds.append(r)
    for name,ls in [('renew_checks',level),('renew_edges',edges),('renew_cycles',cycles),('renew_parameters',marg),('renew_odds',odds)]:
        summary(('partial_'if part else '')+name,ls)
    for r in odds:
        print(r['run'],r['key'],*(v+' %.5g'%r[v]for v in ['A0','B0','AB_A','AB_B','closure','cautious']))
if __name__=='__main__':main('--part' in sys.argv)

