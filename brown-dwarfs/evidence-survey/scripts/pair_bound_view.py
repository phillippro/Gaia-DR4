"""Independent Gaia track peak audit for 25 systems.

A constrained optimum below a free circular peak tests only whether the
entire improvement could be reproduced under this specific orbital model.
It does not constrain an unobserved signal from a different physical model.
"""
from robust_summary import *
import numpy as np
def f(r,k):return float(r[k])
def field(r,cols):return {k:r[k] for k in cols.split()}
def bound():
    g=read('results/pair_amplitude_bounds.csv')
    groups=group(g,'sample key setting body source')
    raw=stack('extended/geometry/dark_*csv')+stack('paired/geometry/dark_*csv')
    for t in raw:
        t.setdefault('label','base')
        r,=groups[t['sample'],t['key'],t['setting'],'B','max']
        for c in ('period','delta'):assert abs(f(r,c)-f(t,c))<1.e-6
        assert f(t,'upper')>=f(t,'lower')-1.e-6 and f(t,'q')<=.1000001
        assert f(t,'e')<=.8000001 and abs(f(t,'cosi'))<=1.000001
        assert f(r,'Plo')-1.e-7<=f(t,'period_fit')<=f(r,'Phi')+1.e-7
        assert int(t['confirmed'])+int(t['cannot'])<=1
        if t['width']=='0':assert abs(f(r,'period')-f(t,'period_fit'))<1.e-7
        if t['label'].startswith('scale'):assert f(t,'host')==80.
        else:assert abs(f(r,'m_host_Mj')-f(t,'host'))<1.e-5
    summary('pair_feasible_orbits',raw)
    boxes=group(raw,'sample key setting width')
    names={t['key']:t['name'] for t in read('paired/targets.csv')+read('extended/targets.csv')}
    null=group(read('results/paired_nulls.csv')+read('results/extended_nulls.csv'),'key setting law')
    power=group(read('results/paired_recovery.csv')+read('results/extended_recovery.csv'),'key setting lo q')
    def enclose(r,H,m,extra):
        kind='point' if m=='0' else 'interval'
        alpha=(H/f(r,'m_host_Mj'))**(1./3.)
        gain=f(r,'delta');chi=f(r,'chi')
        # Restrict only the amplitude scale. Position, velocity and all
        # fitted jitter values stay at their original astrometric solution.
        w=min(chi,.10*alpha*f(r,kind+'_projection'))
        upper=2.*w-w*w/chi;lower=0.;evidence=[]
        if f(r,'q_circular')<=.1*alpha:lower=gain
        for b in extra:
            if abs(f(b,'host')-H)<1.e-6:
                upper=min(upper,f(b,'upper'));lower=max(lower,f(b,'lower'))
                evidence.append(b['label'])
        assert lower<=upper+1.e-5
        return dict(upper=upper,lower=lower,cannot=int(upper<gain-1.e-6),
             possible=int(lower>=gain-1.e-7),slack=upper-gain,methods=' '.join(['grid']+evidence))
    checked=[];controls=[]
    for r in g:
        if r['source']!='max':continue
        k=r['key'];s=r['setting'];sample=r['sample']
        row=dict(**field(r,'key sample setting period m_host_Mj pi Plo Phi delta alpha maximum_alpha q_circular interval_qmin'),
             name=names[k],primary=int(s in ('shared','common')))
        for m,tag in [('0','point'),('1','interval')]:
            extra=boxes[sample,k,s,m]
            for h,suffix in [(f(r,'m_host_Mj'),''),(80.,'_80')]:
                d=enclose(r,h,m,extra)
                row.update({tag+suffix+'_'+v:w for v,w in d.items()})
        for law in ('normal','sign','block3','planet'):
            paths=null[k,s,law]
            if not paths:continue
            x,=paths
            row['grid_p_'+law]=x['p_Bonly']
            if law=='normal':row.update(grid_period=x['PB'],any_p_normal=x['p_B'],threshold=x['B99'])
        for u in ('10.0','30.0','100.0'):
            v=power[k,s,u,'0.1']
            if not v:continue
            x,=v
            for lab in ['period','planet_period','sign_period','site','wrong_A','wrong_B','forced_host']:
                row[lab+'_'+u[:-2]]=x[lab]
        controls.append(row)
        if row['primary']:checked.append(row)
    summary('pair_control_bounds',controls)
    assert len(checked)==len({r['key'] for r in checked})==25
    assert all('grid_p_normal' in r and 'period_100' in r for r in checked)
    for name in ['point','interval','interval_80']:
        print(name,len(checked),sum(r[name+'_cannot'] for r in checked),sum(r[name+'_possible'] for r in checked))
    summary('pair_peak_test',checked)
if __name__=='__main__':bound()
