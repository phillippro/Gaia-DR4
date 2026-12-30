"""Remove same-star duplicate windows before estimating comparison residuals."""
from select_list import *
from collections import defaultdict
Z=P/'near'
def reduce(rows):
    groups=defaultdict(list)
    for r in rows:groups[r['source_id']].append(r)
    keep=[];audit=[]
    for sid,v in sorted(groups.items()):
        clusters=[]
        for r in sorted(v,key=lambda y:float(y['t'])):
            if not clusters or float(r['t'])-float(clusters[-1][0]['t'])>120./86400.:clusters.append([])
            clusters[-1].append(r)
        for vals in clusters:
            q=min(vals,key=lambda r:(-int(r['n']),float(r['formal']),int(r['transit_id'])))
            keep.append(q)
            for item in vals:
                if item is q:continue
                audit.append(dict(field=q.get('field',q.get('key')),source_id=sid,keep=q['transit_id'],omit=item['transit_id'],n=q['n'],n_old=item['n'],
                           dt=abs(float(q['t'])-float(item['t']))*86400.,dy=float(q['y'])-float(item['y'])))
    return keep,audit
if __name__=='__main__':
    for name in ['targets','times']:
        v=rd(Z/(name+'.csv'))
        keep,audit=reduce(v)
        assert len(keep)+len(audit)==len(v)
        print(name,len(v),len(keep),len(audit),len(set(r['source_id']for r in audit)))
        if name=='targets':assert not audit
        else:
            save(Z/'repeats.csv',audit)
            save(Z/'unique.csv',keep)
    v=[r for p in P.glob('input/w??.csv')for r in rd(p)if r['mode']=='standard']
    keep,audit=reduce(v)
    print('all additional pairs',len(v),len(keep),len(audit),audit)
    if audit:save(Z/'repeats_survey.csv',audit)
