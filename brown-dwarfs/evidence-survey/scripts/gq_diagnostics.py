"""One held-out GQ Lup exposure group. Compare alternate reductions separately.
Average paired log-ratios across repetitions of the same calculation. Never
multiply the alternatives or feed a point and a full field to the same fit.
"""
from robust_summary import *
def run():
    d='young/tables/'
    edges={(r['rep'],int(r['small'])):r for r in read(d+'gq_repeat_edges.csv')}
    assert len(edges)==4 and all(int(r['large'])==2+int(r['small']) for r in edges.values())
    base=read(d+'gq_ellipse.csv')
    for r in base:
        r.update(tag=r['version'],task='-1',fit='ellipse' if r['version']=='published' else 'coordinate',noise='Gaussian',
                safe=r['ln_relative_uniform'],science='')
    items=base+stack(d+'gq_pred_*.csv')
    cols='tag task fit noise science sd'
    comparisons=[];stats=[]
    for keys,grouped in group(items,cols).items():
        dd=dict(zip(cols.split(),keys))
        by={(r['rep'],int(r['model'])):r for r in grouped}
        assert len(by)==len(grouped)==8
        for j,case in [(0,'B0'),(1,'AB_A')]:
            rows=[]
            for rep in ('0','1'):
                e=edges[rep,j];a,b=by[rep,j],by[rep,j+2]
                train=float(e['lnBF']);dn=float(e['delta_nested'])
                update=float(b['safe'])-float(a['safe'])
                analytic=float(b['ln_relative_uniform'])-float(a['ln_relative_uniform'])
                new=train+update
                row=dict(**dd,edge=case,rep=rep,train=train,nested=dn,update=update,delta_no_floor=analytic,
                         total=new,ratio=exp(new),nested_total=dn+update,
                         overlap=float(e['overlap']),ess=min(floats([a,b],'unique_ess')),peak=max(floats([a,b],'max_weight')),
                         outside=max(floats([a,b],'outside')),split=max(map(abs,floats([a,b],'split'))))
                comparisons.append(row);rows.append(row)
            u=dict(**dd,edge=case)
            for v in ('east','north','reference_distance','edge','rows','mjd','step','profile','profile_error'):
                if v in a:u['map_'+v]=float(a[v])
            for v in ('train','update','total','nested_total','delta_no_floor'):u[v]=median(floats(rows,v))
            u.update(before=exp(u['train']),predictive=exp(u['update']),after=exp(u['total']),
                     lo=min(floats(rows,'ratio')),hi=max(floats(rows,'ratio')),
                     minESS=min(floats(rows,'ess')),maxWeight=max(floats(rows,'peak')),
                     maxOutside=max(floats(rows,'outside')),split=max(floats(rows,'split')),
                     repeat_width=log(max(floats(rows,'ratio'))/min(floats(rows,'ratio'))))
            u['warning']=int(u['minESS']<100 or u['maxWeight']>.08 or u['split']>.10 or
                             u['maxOutside']>.01 or u['repeat_width']>.4 or u.get('map_edge',0.)>.01)
            stats.append(u)
    summary('gq_prediction_repeats',comparisons)
    summary('gq_prediction',stats)
    for s in stats:
        if (s['tag'] in ('published','file_center') and s['sd'] in ('0.0','0.2')) or (s['task']=='0' and s['noise']=='main' and s['sd'] in ('0.2','0.5')):
            print(s['tag'],s['edge'],s['sd'],*[round(s[c],4) for c in ('before','predictive','after','lo','hi','minESS','split','warning')])
if __name__=='__main__':run()
