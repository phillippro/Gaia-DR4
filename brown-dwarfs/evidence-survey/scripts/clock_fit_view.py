"""Amplitudes conditional on fixed, previously selected CRIRES+ templates."""
from robust_summary import *

def run():
    arch=read('spectral/profiles/clock/archive.csv')
    tabs=stack('spectral/profiles/clock/compare_*.csv')
    assert len(arch)==3 and max(floats(arch,'residual_error'))<1.e-7
    assert len(tabs)==1176
    summary('cd_clock_input',arch)
    flags=[];rows=[]
    names='extraction held slopes label'
    for key,both in sorted(group(tabs,names).items()):
        q,s=sorted(both,key=lambda x:int(x['jitter_order']))
        assert (q['jitter_order'],s['jitter_order'])==('36','60')
        assert (q['order'],s['order'])==(('12','20') if s['slopes']=='1' else ('0','0'))
        assert q['n']==s['n'] and float(s['scale'])==250.
        t=dict(zip(names.split(),key))
        for a,b in [('ln',.0001),('delta',.0001),('K1',.00001),('K2',.00001),
                    ('sd1',.00001),('sd2',.00001),('neg1',.00001),('neg2',.00001),
                    ('J',.002),('odd',.00001),('even',.00001)]:
            if s[a]=='':assert q[a]=='';continue
            t[a]=abs(float(q[a])-float(s[a]))
            assert t[a]<b
        flags.append(t)
        s['err_ln']=t['ln']
        s['err_delta']=t['delta']
        rows.append(s)
    summary('cd_clock_grid',flags)
    summary('cd_clock_runs',rows)
    basic='extraction held slopes'
    out=[]
    for k,g in sorted(group(rows,basic).items()):
        a={v['label']:v for v in g}
        assert len(a)==len(g)==7
        z=dict(zip(basic.split(),k));z.update(n=a['ctrl']['n'])
        if z['held']=='same':assert int(z['n'])==21
        delta=lambda l:float(a[l]['delta'])
        for tag in ['one','oneF','outer','outerF','two','twoF']:
            z['ln_'+tag]=delta(tag)
        z.update(ln_added=delta('two')-delta('outer'),ln_two_over_one=delta('two')-delta('one'),
                 ln_fixed_ratio=delta('twoF')-delta('oneF'),ln_constraint=delta('oneF')-delta('one'))
        for prefix,target,idx in [('one','one',1),('long','two',1),('short','two',2)]:
            for f in ('K','sd','neg'):
                z[f+'_'+prefix]=float(a[target][f+str(idx)])
        for label in ('ctrl','one','two','oneF'):
            for value in ('J','odd','even'):
                z[label+'_'+value]=float(a[label][value])
        out.append(z)
    assert len(out)==84
    held=[]
    for k,g in group(out,'extraction slopes').items():
        full,=[v for v in g if v['held']=='all']
        for v in g:
            if v['held']=='all':continue
            a=dict(extraction=k[0],slopes=k[1],omitted=v['held'],n_omitted=int(full['n'])-int(v['n']))
            for key in [q for q in full if q.startswith('ln_')]:
                a[key]=full[key]-v[key]
            a.update(shift_K=full['K_one']-v['K_one'],shift_secondary=full['K_short']-v['K_short'])
            held.append(a)
    summary('cd_clock',out)
    summary('cd_clock_omission',held)
if __name__=='__main__':run()
