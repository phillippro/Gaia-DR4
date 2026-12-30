"""Cross-check changes in the assumed mass and which images are used.
The mass grid other than its nominal mass is conditional, holding
the outer acceleration prior fixed. Report only the actual (joint) mass
case in the primary table. Keep low-model-only reanalyses distinct.
"""
from paired_view import *
import wide_profile_view as wp
from wide_profile_view import unique
def audit():
    tests=[]
    for a in ('pi','mac'):
        t=read('extended/contrast_'+a+'.csv')+read('extended/contrast2_'+a+'.csv')
        if (D/'extended/contrast3_pi.csv').exists():
            assert len(t)==76
            t+=read('extended/contrast3_'+a+'.csv')
            assert len(t)==88
        else:assert len(t)==76
        w=max(floats(t,'err_total')+floats(t,'err_ref')+floats(t,'err_dense'));assert w<3.e-6
        tests.append(dict(stage='cross',machine=a,calculations=sum(floats(t,'n')),worst=w))
    t=stack('extended/ctest_*.csv')
    assert len(t)==(176 if (D/'extended/ctest_Colours.csv').exists() else 128)
    v=max(floats(t,'score'));assert v<1.e-5
    tests.append(dict(stage='posterior',machine='pi',calculations=sum(floats(t,'n')),worst=v))
    summary('contrast_tests',tests)
def run():
    audit()
    fits=stack('extended/contrast/fit_*.csv');bridges=stack('extended/contrast/bridge_*.csv')
    total=22 if (D/'extended/ctest_Colours.csv').exists() else 16
    assert len(fits)==total*8+22*4 and len(bridges)==total*8,(len(fits),len(bridges))
    f=unique(fits,'case j rep')
    for x in fits:
        if x['case'].endswith(('Free','Broad','edgeW')):assert x['wing_mean']
    members=analyze(bridges,fits,'contrast')
    odds=unique(members,'case');assert len(odds)==total
    wp.custom='contrast'
    u=wp.profiles()
    v=[x for x in u if x['nominal']=='1']
    A=unique(v,'case region p0 p1 edge')
    assert len({x['case'] for x in v})==total+22
    C=group([x for x in fits if x['j']=='0'],'case')
    out=[]
    for (c,),q in sorted(C.items()):
        assert len(q)==2
        x=q[0];z=dict(key=c.split('-')[0],case=c,full=int((c,) in odds))
        for k in 'n_A n_B paired nhip images nground nrvs assumed_star assumed_secondary'.split():z[k]=x[k]
        join(z,q,'wing_mean sA50 sB50 coef_ephem')
        for e in ['B0','AB_A']:
            for b,p0,p1,l in [('full','10.0','300.0','broad'),('fourfive','100.0','300.0','focus'),
                  ('last','100.0','300.0','top'),('large','100.0','300.0','high'),('one','60.0','130.0','one')]:
                if (c,b,p0,p1,e) not in A:continue
                r=A[c,b,p0,p1,e]
                assert abs(float(r['mass'])-float(z['assumed_secondary']))<1.e-7
                z[l+'_'+e]=r['BF']
                for k in ['min_BF','max_BF','caution','ess','parent_ess','posterior_fraction']:z[l+'_'+e+'_'+k]=r[k]
        if z['full']:
            r=odds[c,]
            z['cycle']=r['closure_selected'];z['star_flag']=r['flag_A0'] or int(abs(z['cycle'])>.5)
            z['moon_flag']=r['caution_B']
            for k in ['A0','B0','AB_A','AB_B','mix']:z[k]=r['BF_'+k]
            z['focus_mix']=(z['focus_B0']+z['A0']*z['focus_AB_A'])/(1.+z['A0'])
            z['profile_mix']=(z['broad_B0']+z['A0']*z['broad_AB_A'])/(1.+z['A0'])
            z['profile_gap']=log(z['profile_mix']/z['mix'])
        out.append(z)
    if (D/'extended/cdir_pi.csv').exists():
        tests=stack('extended/cdir_*.csv')
        assert len(tests)==24 and max(floats(tests,'error'))<3.e-6
        direct=wp.restricted(unique(u,'case mass region p0 p1 edge'))
        assert len(direct)==12
        for a in out:
            key=(a['case'],str(round(float(a['assumed_secondary']),7)),'fourfive','100.0','300.0')
            if key+('B0',) not in direct:continue
            for method in ('B0','AB_A'):
                h=direct[key+(method,)]
                a['fit_'+method]=h['BF'];a['fit_'+method+'_warning']=h['caution']
                a['fit_'+method+'_delta']=h['delta']
            a['fit_mix']=(a['fit_B0']+a['A0']*a['fit_AB_A'])/(1.+a['A0'])
    summary('contrast_summary',out)
    for x in out:
        print(x['case'],x['n_B'],*(round(float(x[k]),3) if k in x else '-' for k in
               'broad_B0 broad_AB_A focus_B0 focus_AB_A mix star_flag moon_flag wing_mean_mid'.split()))
if __name__=='__main__':run()
