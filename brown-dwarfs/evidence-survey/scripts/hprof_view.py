"""HiRISE response tables. Same posteriors and stars, one extraction at a time."""
from robust_summary import *
def run():
    q=stack('tables/hprof_[0-9]*_?.csv')
    out=[]
    keys='hd scheme mask aperture amp sigma scale zero sequence'
    for key,g in group(q,keys).items():
        assert len(g)==3 and len(set(r['seed0'] for r in g))==3
        row=dict(zip(keys.split(),key),n=len(g),samples=int(g[0]['n']),nights=g[0]['nights'])
        join(row,g,'B0 AB_A A0 log0 logA0')
        row['least_eff']=min(min(floats(g,'eff'+k)) for k in '0123')
        row['error_max']=max(max(floats(g,'err'+k)) for k in '0123')
        row['quadrature']=max(floats(g,'check'))
        row['integral_diff']=max(floats(g,'amp_error'))
        row['score_BA']=row['log0_mid']-row['logA0_mid']
        out.append(row)
    assert len(out)==216
    summary('hirise_response',out)
    checks=[]
    for (k,w),g in group([r for r in q if r['aperture']=='0'],'hd sequence').items():
        data=dict(hd=k,selection=w,experiments=len(g)//3)
        join(data,g,'B0 AB_A A0')
        data['worst']=max(abs(float(v[l])) for v in g for l in ['B0','AB_A'])
        data['change_max']=exp(data['worst'])-1.
        x=[r for r in out if r['hd']==k and r['sequence']==w and r['mask']=='90' and r['aperture']=='0'
           and float(r['zero'])==1. and float(r['scale'])==1. and float(r['sigma'])==1. and float(r['amp'])==.05]
        assert len(x)==1
        for key in 'score_BA log0_mid logA0_mid B0_mid AB_A_mid'.split():data['ref_'+key]=x[0][key]
        checks.append(data)
    summary('hirise_sensitivity',checks)
    ins=[]
    for tag in ['early24','sepB','apr4','apr5']:
        for v in read('hirise/'+tag+'_injections.csv'):
            if v['part']!='all' or float(v['cut'])!=.9:continue
            if v['template']!='bt1600' or float(v['rotation'])!=10.:continue
            ins.append(v)
    summary('hirise_recovery',ins)
if __name__=='__main__':run()
