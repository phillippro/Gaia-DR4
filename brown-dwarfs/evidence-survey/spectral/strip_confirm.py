"""Inject the fitted brightness patterns, including the high contrasts
needed to match the observed line asymmetry. Do not use the linear
prediction to decide how well a proposed pattern works.
"""
import strip_patterns as sp
from strip_more import *
DIR=sp.ROOT/'end'
def proposed(k):
    source=sp.MODES[k]
    path=sp.ROOT/source
    experiments=[];records=[]
    for setname in ['exact','limited']:
        for r in bg.read(path/(setname+'.csv')):
            if r['mask']!='full' or r['subset']!='full':continue
            form,lab,motion=r['mode'],r['channels'],r['motion']
            if motion not in ['no','published']:continue
            if setname=='exact':
                if not ((form=='gray'and lab=='rigid_odd')or (form=='patch'and lab=='plus_T')):continue
                if float(r['worst'])>=1.:continue
                head='flat' if form=='gray'else 'match'
            else:
                if form!='patch' or lab not in ['all','plus_T']:continue
                limit=float(r['limit'])
                if limit not in ([.3,.5,.7,.999]if k==0 else [.5]):continue
                head=('all' if lab=='all' else 'three')+str(round(limit*100.))
            name=head+('Pure'if motion=='no'else'Orbit')
            value=lambda s:np.array([float(r[s+str(i)])for i in range(4)])
            a=value('g');b=value('c');velocity=float(r['K'])*.001
            assert max(abs(a)+abs(b))*float(r['peakphase'])<1.
            experiments.append((name,a,b,velocity,source))
            records.append(dict(name=name,method=setname,**r))
    assert len({v[0]for v in experiments})==len(records)
    return experiments,records
def active(code):
    if code=='all':return list(range(8))
    return [int(v)for v in code.split(',')]
def batches(active_modes):
    schedule=[]
    for k in active_modes:
        ex,rec=proposed(k)
        for start in range(0,len(ex),5):
            part=ex[start:start+5]
            schedule.append((k,part))
    return schedule
if __name__=='__main__':
    j=int(sys.argv[1]);mode=sys.argv[2];modes=active(sys.argv[3])
    if mode=='list':
        print(len(batches(modes))*N)
        for k in modes:
            exp,tab=proposed(k);print(k,[r[0]for r in exp])
    if mode=='inject':
        k,part=batches(modes)[j//N]
        run(eligible()[j%N],[e[0]for e in part],experiments=part,folder=DIR/sp.MODES[k])
    if mode=='reduce':
        k=modes[j];folder=DIR/sp.MODES[k]
        part,tab=proposed(k);bg.save(folder/'selected.csv',tab)
        snapshot(part,folder,folder,True)
