"""Hold back the next two sets of 24 field stars in the original hash ordering."""
from windows import records,DATA,ROOT,url,sys,json,M
def reserve():
    rows=records(ROOT/'out/field_frame.tsv')
    ids=[z['source_id'] for bin0 in ('4.0','4.5') for z in sorted(
        [v for v in rows if v['band']==bin0 and v['frame']=='True'],key=lambda v:v['rank_hash'])[120:144]]
    assert len(ids)==len(set(ids))==48
    assert not (set(ids)&{z['source_id'] for z in rows if (z['previous']=='True' or z['census']=='True' or z['selected']=='True')})
    base={'check_%02d'%(i//12):url(ids[i:i+12]).replace('EPOCH_IMAGE','EPOCH_ASTROMETRY') for i in range(0,len(ids),12)}
    p=DATA/'reserve.json'
    if '--plan' in sys.argv and not p.exists():
        p.write_text(json.dumps(base,indent=2)+'\n')
    assert json.loads(p.read_text())==base
    return ids,base
if __name__=='__main__':
    items,req=reserve()
    print('Reserved',len(items),'stars across',len(req),'requests.')
