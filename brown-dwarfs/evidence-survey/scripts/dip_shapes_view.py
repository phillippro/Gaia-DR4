"""Compare the conditional shape fits, time grids and exact quadrature."""
from ground_view import *
def run():
    ref=rows('shapes/archCheck/check_*.csv',24)
    grids=[];inputs=[];search=[]
    for tag,num in [('archMain',21),('archFine',3)]:
        grids.extend(rows(f'shapes/{tag}/grid_*.csv',num))
        inputs.extend(rows(f'shapes/{tag}/input_*.csv',num))
        search.extend(rows(f'shapes/{tag}/fit_*.csv',num))
    design='tag job subset shape clock flux'
    u=by(ref,design)
    assert len(ref)==len(u)==len(search)==1548
    check(inputs,'transfer',5.e-6)
    for k,v in [('refit_err',1.e-5),('width_err',.1),('quad_err',1.e-6),('quad_power',1.e-5),('speed',.001)]:
        check(ref,k,v)
    check([r for r in ref if r['clock']=='nominal'],'interp',.001)
    check(ref,'interp',.32)
    for s in search:
        k=tuple(s[j]for j in design.split());r,=u[k]
        assert all(r[j]==s[j]for j in s)
        if r['subset']=='all':
            assert abs(n(r,'exact_early')+n(r,'exact_late')-n(r,'exact'))<1.e-5
        if r['clock']=='nominal':assert n(r,'first_h')==n(r,'last_h')==0.
    bits=by(inputs,'tag job')
    for (tag,i),g in bits.items():
        bad=[v['cycle']for v in g if v['complete']=='0']
        assert sorted(bad)==(['113','114']if g[0]['source'].startswith('TP')else ['114'])
    x=[]
    for lab,t in grouped(ref,'tag job source model site slope mass shape clock flux'):
        h={v['subset']:v for v in t};assert len(h)==6
        y=h['all']
        d=dict(**lab,**{k:y[k]for k in 'radius e b t14 t23 exact first_h last_h exact_early exact_late'.split()})
        d.update(early_to_late=h['early']['exact_late'],late_to_early=h['late']['exact_early'],
            omit76=h['no76']['exact'],omit14=h['no14']['exact'],partial=h['partial']['exact'],
            verification=max(abs(n(v,'interp'))for v in t))
        if y['source'].startswith('TP'):
            d['without_partial']=n(y,'exact')-n(y,'exact113')
            d['late_to_early_uses_partial']=1
        else:d['without_partial']=n(y,'exact');d['late_to_early_uses_partial']=0
        x.append(d)
    output('dip_shapes',x);output('dip_shape_checks',ref)
    output('dip_shape_grid',grids);output('dip_shape_data',inputs)
if __name__=='__main__':run()
