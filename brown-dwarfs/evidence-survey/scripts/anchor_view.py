"""Hipparcos and optical velocity extension.
Only compare evidences formed on exactly the same data and flat offsets.
Keep both the large and extended-low-mass A priors explicit.
"""
from paired_view import *
from matched_hosts import readone
from extended_view import nominal
from exchange_view import compute
def audit():
    pri=read('extended/anchor_test_pi.csv')+read('extended/anchor_test_mac.csv')+read('extended/anchor_faint_mac.csv')+read('extended/wing_anchor_mac.csv')+read('extended/wing_anchor_pi.csv')+read('extended/unitcheck_pi.csv')
    ps=stack('extended/anchor_post_*.csv')
    rows=[]
    for v,tag in [(pri,'prior'),(ps,'posterior')]:
        if not v:continue
        assert max(floats(v,'gauss'))<5.e-5
        for t in v:
            assert float(t['score'])<1.e-5+(2.e-9*float(t['absolute']) if tag=='prior' else 0.)
        for (case,),x in sorted(group(v,'case').items()):
            s=dict(case=case,sample=tag,n=sum(map(int,floats(x,'n'))),numbers=x[0]['numbers'],nhip=x[0]['nhip'])
            join(s,x,'gauss fit draw extra velocity rel_rv score absolute',[max],['max'])
            rows.append(s)
    summary('anchor_checks',rows)
def fits():
    fb=stack('extended/anchored/fit_*.csv');bb=stack('extended/anchored/bridge_*.csv')
    f=group(fb,'case');b=group(bb,'case')
    usable=[k for k in sorted(b) if len(f[k])==len(b[k])>=8]
    rows=analyze([r for k in usable for r in b[k]],[r for k in usable for r in f[k]],'anchor')
    g=readone(read('results/anchor_params.csv'),'case model')
    e=readone(read('results/anchor_edges.csv'),'case test')
    old=readone(read('results/extended_odds.csv'),'case')
    masses=[];report=[]
    for r in rows:
        c=r['case'];k=r['key']
        base=old[nominal(k),];n=g[c,'0']
        u=dict(key=k,case=c,base=base['case'],prior_A='small' if 'smallA' in c else 'large')
        for h in 'n_A n_B paired images nhip nrvs nground reps'.split():
            u[h]=int(r[h])
        src=sorted(h for h in n if h.startswith('N_') and n[h])
        assert sum(int(n[h]) for h in src)==u['nrvs']+u['nground']
        for h in src:
            site=h[2:]
            u[h]=n[h];u['jitter_'+site]=n['sigma_'+site+'50']
        for h in ['A0','B0','AB_A','AB_B','mix']:
            u[h]=r['BF_'+h];u['base_'+h]=float(base['BF_'+h])
            if h=='mix':continue
            j=e[c,h]
            u['log_'+h]=r['ln_'+h];u['method_'+h]=j['method'];u['caution_'+h]=j['caution']
            u['ns_span_'+h]=float(j['ns_hi'])-float(j['ns_lo'])
            u['bridge_overlap_'+h]=j['min_overlap']
            u['ns_warning_'+h]=int(j['ns_warning'])
        u['cycle']=r['closure_selected'];u['moon_warn']=int(r['caution_B'])
        u['host_warn']=int(r['flag_A0'] or u['ns_warning_A0'] or abs(u['cycle'])>.5)
        u['moon_low']=r['BF_min'];u['moon_high']=r['BF_max']
        u['mean_dvdt']=n.get('mean_dvdt','')
        for h in ['mB95','PB50','aB95','sB50']:u[h]=g[c,'B'][h]
        for h in ['mA95','PA50','aA95','sA50']:u[h]=g[c,'A'][h]
        report.append(u)
        if k=='g239':
            for h in ('0','B','A','AB'):
                obj=g[c,h];z=dict(case=c,model=h,prior_A=u['prior_A'],instances=obj['reps'])
                for q in 'MA05 MA50 MA95 MB05 MB16 MB50 MB84 MB95 MB50_range B_lt80 B_lt75 wideM_B05 wideM_B50 wideM_B95 wideM_B_lt80 wideM_ESS tightM_B05 tightM_B50 tightM_B95 tightM_B_lt80 tightM_ESS Pwide05 Pwide50 Pwide95 ewide50 q50 Pedge node_branch ess'.split():
                    z[q]=obj[q]
                aa=[v for v in f[c,] if int(v['j'])==('0','A','B','AB').index(h)]
                join(z,aa,'MB50 B_lt80 node_branch wideM_B_lt80 tightM_B_lt80',[min,max],['low','high'])
                assert abs(float(z['MB50_range'])-z['MB50_high']+z['MB50_low'])<1.e-6
                z['warning']=int(float(z['MB50_range'])>5 or float(z['Pedge'])>.10 or
                  min(float(z['wideM_ESS']),float(z['tightM_ESS']))<100)
                masses.append(z)
    summary('anchor_summary',report);summary('g239_physical',masses)
    return {r['case'] for r in rows}
def run():
    audit()
    choices=fits()
    paths=sorted(set(f.name.split('_')[1] for f in D.glob('extended/exchange/path_anchor*.csv')))
    complete=[]
    for tag in paths:
        cs=stack('extended/exchange/path_'+tag+'_*.csv')
        if all(x['case'] in choices for x in cs):complete.append(tag)
    if complete:compute(complete,'anchor_exchange',['anchor'])
    for e in read('results/anchor_summary.csv'):
        print(e['case'],*(round(float(e[q]),4) for q in 'B0 AB_A A0 AB_B mix cycle host_warn moon_warn'.split()))
if __name__=='__main__':run()
