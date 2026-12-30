"""Report ranges over the three rotations of training/calibration/validation.
All forecasts use zero-point-free changes in each independently measured quantity.
"""
from robust_summary import *
H='spectral/profiles/design_'
def fold(file,columns,stats):
    a=stack(H+file+'_?_?.csv')
    out=[]
    for g,x in group(a,columns).items():
        assert len(x)==3 and {r['train'] for r in x}=={'0','1','2'}
        assert all(int(r['n'])==49152 and
                   len({r['train'],r['cal'],r['valid']})==3 for r in x)
        r=dict(zip(columns.split(),g))
        r['n_each']=x[0]['n'];r['reps']=len(x)
        join(r,x,stats)
        out.append(r)
    assert out
    return out
def validate():
    p=stack(H+'power_?_?.csv')
    a=stack(H+'alternative_?_?.csv')
    for z in p:
        assert float(z['worst'])>=float(z['threshold']) and float(z['worst'])>=float(z['matched'])
        for t in ['fp','tp']:
            assert 0.<=float(z[t+'_guard'])<=min(float(z[t]),float(z[t+'_match']))<=1.
        assert 0.<=float(z['auc'])<=1.
    j='train program data sigv skyerr sigA null signal alpha world'
    b=group(a,j+' truth')
    for k,x in group(p,j).items():
        assert len(x)==1
        v=x[0]
        if v['null']=='response' and v['signal'] in ['shift','target']:
            for t,l in [('fp',v['null']),('tp',v['signal'])]:
                q,=b[k+(l,)]
                for z in ['', '_guard']:assert v[t+z]==q['pos'+z]
def chosen():
    a=stack(H+'sky_?.csv')
    d={r['i']:r for r in read('spectral/design_dates.csv')}
    b=[]
    table=stack(H+'rank_?.csv')
    obj={k:float(rows[0]['objective']) for k,rows in group(table,'rep v').items()}
    peaks={k[0]:max(floats(x,'objective')) for k,x in group(table,'rep').items()}
    for k,x in group(table,'rep').items():assert len(x)==5005
    for r in a:
        if r['rank']!='1':continue
        v=r['v'].split();sky=r['sky'].split()
        assert set(sky)<=set(v)
        if len(v)==6:
            perf=[obj[key,r['v']]/p for key,p in peaks.items()]
            r.update(ratio_min=min(perf),ratio_max=max(perf),ratio_median=median(perf))
        r['dates']=' '.join(d[k]['date'] for k in v)
        r['positions']=' '.join(d[k]['date'] for k in sky)
        b.append(r)
    assert len(b)==12
    summary('cd_design_schedule',b)
    rows=[]
    for i,r in d.items():
        u=dict(r)
        for option in ['choice','focus','spread','all']:
            x=[q for q in b if q['program']==option]
            u[option+'_vel']=sum(i in t['v'].split() for t in x)
            u[option+'_sky']=sum(i in t['sky'].split() for t in x)
        rows.append(u)
    summary('cd_design_dates',rows)
    c=[]
    for (v,),x in group(table,'v').items():
        d0=[obj[key,v]/p for key,p in peaks.items()]
        c.append(dict(v=v,minimum=min(d0),median=median(d0),maximum=max(d0),
                      low_rank=min(floats(x,'rank')),high_rank=max(floats(x,'rank'))))
    c.sort(key=lambda y:-y['minimum'])
    summary('cd_design_consensus',c[:30])
def main():
    validate();chosen()
    key='program data sigv skyerr sigA null signal alpha world'
    x=fold('power',key,'fp tp fp_guard tp_guard fp_match tp_match auc bhat')
    y=fold('alternative',key+' truth','pos pos_guard')
    summary('cd_design_power',x)
    summary('cd_design_other',y)
    summary('cd_design_primary',[r for r in x if r['null']=='response' and
          r['signal'] in ['shift','target','coupled'] and r['alpha']=='0.01'
          and r['sigv'] in ('0','50') and r['sigA'] in ('0','30') and
          r['skyerr'] in ('0','30','100') and r['program'] in ('choice','spread','all')])
if __name__=='__main__':main()
