"""Specific raw sequence for the sensitive 2 July 2023 observation."""
from manifest import *
def run(body='B'):
    assert body in ['B','c']
    block='3658566' if body=='B' else '3658569'
    sources=[a for a in csv.DictReader(open(D/'night206.csv')) if a['ob_id']==block]
    rows=[];deps=[];master={};counts=defaultdict(int)
    assert len(sources)==(8 if body=='B' else 20)
    for a in sources:
        key=a['dp_id'];data,url=association(key)
        obj=next(r for r in data if r['semantics']=='#this')
        assert obj['ID'].split('?')[-1]==key
        role='sky' if 'SKY' in a['dp_type'] else ('off_axis' if float(a['exposure'])>100 else 'on_axis')
        rows.append(dict(night=60127,raw=key,role=role,block=a['ob_id'],date_release=a['release_date'],exposure=a['exposure'],
            category=obj['eso_category'],bytes=obj['content_length'],details=obj['description'],selector=url,access=obj['access_url']))
        for b in data:
            if b['semantics']!='#calibration':continue
            i=b['access_url'].split('/')[-1]
            v=dict(product=i,category=b['eso_category'],bytes=b['content_length'],access=b['access_url'])
            assert master.setdefault(i,v)==v
            counts[i]+=1
            deps.append(dict(raw=key,night=60127,**v))
    unique=[dict(**v,uses=counts[k]) for k,v in sorted(master.items())]
    assert len(deps)==10*len(sources)
    for lab,v in [('science',rows),('calibrations',unique),('dependencies',deps)]:
        save(lab+('206' if body=='B' else '206c'),v);print(lab,len(v),sum(int(a['bytes']) for a in v))
if __name__=='__main__':run('c' if '--c' in sys.argv else 'B')

