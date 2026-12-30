"""Published-clock comparisons and sensitivity to five alignment visits."""
from robust_summary import *
from wide_profile_view import unique
def run():
    t=stack('extended/clock/orbit_*.csv')
    assert len(t)==364
    checks=[]
    for field,tol in [('check',.0001),('log_norm_err',.0001),('err',.000001)]:
        x=floats(t,field);v=max(x)
        assert v<tol
        checks.append(dict(test=field,max_error=v,minimum_precision=tol))
    summary('clock221_validation',checks)
    q=unique(t,'cut mode angle law')
    g={k[0]:v for k,v in unique(read('extended/windows/hd221356_B_effect.csv'),'transit').items()}
    cat=next(v for v in read('paired/input/nss.csv') if v['key']=='hd221356')
    out=[];d=[];s=[]
    angle=sorted(g,key=lambda k:-float(g[k]['abs_asym']))[:5]
    for x in t:
        f=x['cut'];h=x['law'];r=dict(x)
        if f in ('all','safe'):
            r['n_removed']=31-int(x['nB'])
            r['period']=cat['period'];r['alpha_catalogue']=cat['semi_major_axis']
            r['alpha_scaled']=float(x['factor'])*float(cat['semi_major_axis'])
            r['alpha_scaled_sigma']=float(x['sigma'])*float(cat['semi_major_axis'])
            out.append(r)
            if f=='all':
                y=q['safe',x['mode'],x['angle'],h]
                b=dict(law=h,mode=x['mode'],angle=x['angle'],observations=5)
                for key in ('ln0','ln1','fixed','scaled','delta','d_scaled','d_fixed'):
                    b['predictive_'+key]=float(x[key])-float(y[key])
                assert abs(b['predictive_delta']-b['predictive_ln1']+b['predictive_ln0'])<1.e-7
                d.append(b)
        else:
            assert x['mode']=='hip' and x['angle']=='0'
            sup=int(f.startswith('back'))
            k=angle[int(f[4:])] if sup else x['omit'];v=g[k]
            s0='safe' if sup else 'all'
            y=q[s0,'hip','0',h];diff=1 if sup else -1
            u=dict(law=h,cut=f,n=x['nB'],transit=k,rank=v['rank'],flag=int(k in angle),shift=v['shift'],day=v['day'],W=v['med_asymmetry'])
            for key in ('delta','d_fixed','d_scaled'):
                u[key]=float(x[key]);u['contrib_'+key]=diff*(u[key]-float(y[key]))
            s.append(u)
    summary('clock221_tests',out);summary('clock221_predictive',d);summary('clock221_visits',s)
    y=sorted((x for x in s if x['law']=='raw' and x['cut'].startswith('omit')),key=lambda r:-r['contrib_delta'])
    for u in y[:5]:print(u['rank'],u['transit'],float(u['shift']),round(u['delta'],3),round(u['contrib_delta'],3))
if __name__=='__main__':run()
