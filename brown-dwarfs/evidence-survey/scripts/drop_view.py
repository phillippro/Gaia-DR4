"""Direct re-estimation after masking a Gaia visit or changing the image model.
One row per alternative; conditional ratios are never marginal across masks.
"""
from paired_view import *
import wide_profile_view as wp
from wide_profile_view import unique
def check():
    rows=[]
    for test,field in [('drop','worst'),('wing','error')]:
        for machine in ('mac','pi'):
            g=read('extended/%s_%s.csv'%(test,machine))
            v=max(floats(g,field)+floats(g,'coef_err'))
            assert v<6.e-6
            rows.append(dict(check=test,machine=machine,n=sum(floats(g,'draws')),error=v))
    summary('drop_audit',rows)
def run(final):
    check()
    f=stack('extended/dropfits/fit_*.csv')
    b=stack('extended/dropfits/bridge_*.csv')
    v=unique(f,'case j rep');ids=set(k[0] for k in v)
    for r in f+stack('extended/dropfits/direct/fit_*.csv'):
        case=r['case'].split('_')[0]
        if case.endswith(('Free','Broad')):assert r.get('wing_mean'),(r['case'],r['j'],r['rep'])
    good=[e for e,t in group(b,'case').items() if len(t)==8]
    if final:assert len(good)==7 and len(ids)==45,(len(good),len(ids))
    analyze([q for q in b if (q['case'],) in good],f,'drop')
    wp.drop_mode=True
    U=wp.profiles()
    K='case mass region p0 p1 edge'
    tab=unique(U,K)
    direct=wp.restricted(tab)
    if final:assert len(direct)==14 and all(q['reps']==2 for q in direct.values())
    out=[];repout=[]
    for s in ids:
        a=[u for u in f if u['case']==s and u['j']=='0']
        assert len(a)==2
        q=dict(case=s,mask=s.split('-')[-1],near='hip' in s,angle=int('angle' in s))
        for k in ['n_A','n_B','paired','nground','nhip']:q[k]=int(a[0][k])
        join(q,a,'sB50 sA50 wing_mean mean_dvdt')
        for edge,small in [('B0','0'),('AB_A','1')]:
            if (s,small,'0') not in v:continue
            assert (s,small,'1') in v
            for reg,p0,lab in [('full','10.0','broad'),('fourfive','100.0','local')]:
                k=(s,'60.0',reg,p0,'300.0',edge)
                r=direct.get(k,tab[k]);label=lab+'_'+edge
                q[label]=r['BF'];q['warning_'+label]=r['caution']
                q['origin_'+label]='restricted' if k in direct else 'quadrature'
                q['min_'+label]=r['min_BF'];q['max_'+label]=r['max_BF']
                q['ess_'+label]=r.get('parent_ess',r.get('eff_parent_min'))
                q['peak_'+label]=r.get('parent_max',r.get('high_parent_max'))
                q['quad_'+label]=tab[k]['BF']
            q['posterior_'+edge]=float(tab[s,'60.0','fourfive','100.0','300.0',edge]['prior'])*q['local_'+edge]/q['broad_'+edge]
        out.append(q)
    odds=unique(read('results/drop_odds.csv'),'case')
    for q in out:
        c=q['case']
        if (c,) not in odds:continue
        r=odds[c,]
        for k in ['A0','B0','AB_A','AB_B','mix']:
            q['joint_'+k]=float(r['BF_'+k])
        q['cycle']=float(r['closure_selected'])
        q['caution_B']=int(r['caution_B'])
        q['caution_A']=int(r['flag_A0'])
        q['local_mix']=(q['local_B0']+q['joint_A0']*q['local_AB_A'])/(1.+q['joint_A0'])
    out.sort(key=lambda r:r['case'])
    summary('drop_summary',out)
    for q in out:
        print(q['case'],q['n_B'],*(round(q[k],3) if k in q else '-' for k in
                'broad_B0 local_B0 warning_local_B0 local_AB_A joint_mix local_mix wing_mean_mid'.split()))
if __name__=='__main__':run('--prelim' not in sys.argv)
