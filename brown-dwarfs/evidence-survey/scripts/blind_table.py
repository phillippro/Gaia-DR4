"""Summarize the blind frequency experiment and check against the
analytic power of the excess-motion test for precisely the same orbits.
"""
from absolute_tables import *
def build(save_output=False):
    solutions={r['id']:r['name']for r in read(D/'results'/'all_targets.csv')}
    rates=sorted(S.glob('blind_*_rates.csv'))
    assert len(rates)==14
    index={(r['hd'],r['program'],r['sA'],r['period'],r['mass']):r for r in read(D/'results'/'sum14_modes_power.csv')
         if r['alternate']=='0' and r['sA']==r['sR'] and r['season']=='0'}
    a=[];b=[];c=[]
    for path in rates:
        prefix=path.stem[:-len('rates')]
        a.extend(read(path));b.extend(read(S/(prefix+'check.csv')));c.extend(read(S/(prefix+'nulls.csv')))
    assert (len(a),len(b),len(c))==(5040,72,360)
    for r in b:
        assert int(r['n_cal'])==65536 and int(r['single_k'])==655 and int(r['multi_k'])==46
        assert 0<float(r['single'])<float(r['multi'])
        assert float(r['min_ratio'])>1.e-9 and float(r['dense_err'])<1.e-9
    assert len(set((r['hd'],r['plan'],r['rep'])for r in b))==72
    null={}
    for r in c:
        key=tuple(r[v]for v in 'hd plan sigma rep star'.split())
        assert key not in null
        null[key]=r
        assert 0<=int(r['fp14'])<=int(r['fp'])<=int(r['fp_unprotected'])<=8192
    for r in a:
        assert int(r['n'])==8192 and 0<=int(r['matched'])<=int(r['kept'])<=8192
        A=int(r['passes']);B=int(r['right'])
        assert 0<=int(r['right14'])<=B<=A<=int(r['unshielded'])<=int(r['kept'])
        assert int(r['right14'])<=int(r['passes14'])<=A
        assert B+sum(int(r[z])for z in ['yr_alias','harmonic','other'])==A
        assert B<=int(r['correct_peak'])<=int(r['kept'])
        assert int(r['twin_right14'])<=int(r['twin_right'])<=int(r['twin_B'])<=int(r['matched'])
        assert 0<=int(r['stellar14'])<=int(r['stellar'])<=int(r['matched'])
        z=null[tuple(r[v]for v in 'hd plan sigma rep star'.split())]
        for field,w in [('stellar','fp'),('stellar14','fp14')]:
            assert int(r[field])<=int(z[w])
            if r['matched']==r['n']:assert r[field]==z[w]
    summary=[];cells=[];dif=[]
    keys='hd plan sigma period mass'
    def add(rows,col):return sum(int(t[col])for t in rows)
    def fraction(rows,col,cond='kept'):
        n=add(rows,cond)
        return add(rows,col)/n if n else ''
    for key,g in group(a,keys).items():
        assert len(g)in(4,6)and len(set((r['rep'],r['star'])for r in g))==len(g)
        comp=index[key]
        v=dict(zip(keys.split(),key))
        v['system']=solutions[v['hd']]
        v['total']=add(g,'n')
        assert v['total']==int(comp['n'])
        for label,metric,control in [('kept','eligible','min_valid'),('matched','matched','min_pair')]:
            v[label]=add(g,label)
            v[control]=min(int(r[label])for r in g)
            assert v[control]==int(comp[control])
            assert abs(v[label]/v['total']-float(comp[metric]))<1.e-9
        for name in ['energy','passes','right','passes14','right14','unshielded','correct_peak','yr_alias','harmonic','other']:
            v[name]=fraction(g,name)
        for name in ['stellar','stellar14','twin_B','twin_right','twin_B14','twin_right14']:
            v[name]=fraction(g,name,'matched')
        for star,lbl in (('0','noA'),('1','planet')):
            u=[r for r in g if r['star']==star]
            v['right_'+lbl]=fraction(u,'right')
        for name in ['right','right14']:
            w=[fraction([r],name)for r in g if int(r['kept'])]
            v[name+'_min']=min(w) if w else ''
            v[name+'_max']=max(w) if w else ''
        v['given_flag']=fraction(g,'right','passes')
        v['analytic']=comp['power']
        if v['min_valid']>=500:
            dif.append(abs(v['energy']-float(comp['power'])))
            assert dif[-1]<3/math.sqrt(v['kept']),v
        summary.append(v)
    for key,g in group(c,'hd plan sigma').items():
        assert len(g)==len({(r['rep'],r['star']) for r in g}) in (4,6)
        v=dict(zip(('hd','plan','sigma'),key))
        v['system']=solutions[v['hd']]
        v['n']=add(g,'n')
        for k in 'fp fp14 fp_unprotected outside energy'.split():
            v[k]=fraction(g,k,'n')
        for col in ('single','multi'):
            u=[float(r[col])for r in g]
            v[col+'_min']=min(u);v[col+'_max']=max(u)
        cells.append(v)
    focus=[r for r in summary if r['plan']=='three' and r['sigma']=='30' and r['mass']=='0.4']
    assert (len(summary),len(cells),len(focus))==(980,70,98)
    print('systems, summary rows, energy checks',len(rates),len(summary),len(dif),'max delta',max(dif))
    print('independent pure Gaussian trials',add(b,'n_cal'),fraction(b,'validate','n_cal'),fraction(b,'validate_multi','n_cal'))
    print('all null draws',add(c,'n'),fraction(c,'fp','n'),fraction(c,'fp14','n'))
    for group0 in (a,b,c):
        for r in group0:r['system']=solutions[r['hd']]
    if save_output:
        for name,table in zip(('rates','thresholds','test','power','nulls','focus'),(a,b,c,summary,cells,focus)):
            save(D/'results'/('sum14_blind_'+name+'.csv'),table)
    else:
        for name,table in zip(('rates','thresholds','test','power','nulls','focus'),(a,b,c,summary,cells,focus)):
            original=read(D/'results'/('sum14_blind_'+name+'.csv'))
            assert len(table)==len(original)
            for r,old in zip(table,original):
                for k,v in r.items():
                    if str(v)==old[k]:continue
                    assert abs(float(v)-float(old[k]))<=1.e-8,(k,v,old[k])
    return focus
if __name__=='__main__':build('--write'in sys.argv)
