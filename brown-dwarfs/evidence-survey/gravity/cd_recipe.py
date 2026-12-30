"""Trace CD−35 2722 and HD 30003 dual fields to the raw sequences.

Where an unconsolidated exposure has no matching Phase-3 product, adopt
the same block's parameters but the exposure's own CalSelector masters.
Mark those choices explicitly. Duplicate raw header entries never imply
additional integrations. No 2026 proprietary observations are used.
"""
from manifest import association
from verify_raw import *
def main():
    rows0=[];dep=[];masters={};block={};cat={}
    for r in rows(D/'cd_raw.csv'):
        if r['target'] not in ('CD-35 2722','HD 30003 A') or float(r['mjd_obs'])>60300:continue
        raw=r['dp_id'];a,url=association(raw)
        this=next(m for m in a if m.get('semantics')=='#this')
        assert this['ID'].split('?')[-1]==raw
        role='sky' if 'SKY' in r['dp_type'] else ('off_axis' if r['target'].startswith('CD') else 'binary')
        b=r['ob_id'];night=int(float(r['mjd_obs']))
        q=dict(night=night,raw=raw,role=role,block=b,date_release=r['release_date'],exposure=r['exposure'],
               category=this['eso_category'],bytes=this['content_length'],details=this['description'],selector=url,
               access=this['access_url'])
        rows0.append(q)
        cat[raw]=q['category'];block[raw]=b
        for m in a:
            if m.get('semantics')!='#calibration' or m.get('eso_category')=='DUAL_CAL_VIS':continue
            key=m['access_url'].rsplit('/',1)[1]
            v=dict(product=key,category=m['eso_category'],bytes=m['content_length'],access=m['access_url'])
            assert masters.setdefault(key,v)==v
            dep.append(dict(raw=raw,night=night,**v))
    assert len(rows0)==32
    write(D/'sciencecd.csv',rows0)
    write(D/'dependenciescd.csv',dep)
    write(D/'calibrationscd.csv',list(masters.values()))
    src=Path(os.environ.get('BD_CD_OIFITS',D/'archive_cd'))
    hk={};seen={};used={};params=[];p='ESO PRO REC1 '
    for t in rows(D/'cd_prefixes.csv'):
        if t['used']!='1':continue
        i=t['id']
        fn=src/('cd_'+i+'.fits')
        assert fingerprint(fn)==t['sha256']
        h=fits.getheader(fn)
        assert h[p+'PIPE ID']=='gravity/1.9.7'
        def key(k):return [m[:-4] for m in h if m.startswith(p+k) and m.endswith(' NAME')]
        items=[(h[m+'NAME'].removesuffix('.fits'),h[m+'CATG']) for m in key('RAW')]
        sky=list(dict.fromkeys(x for x,c in items if c=='DUAL_SKY_RAW'))
        obj=list(dict.fromkeys(x for x,c in items if c!='DUAL_SKY_RAW'))
        assert len(sky)<=1 and obj and all(cat[x]==c for x,c in items)
        for x in obj:
            assert x not in seen
            seen[x]=i;used[block[x]]=i
        for k in key('PARAM'):
            params.append(dict(reference='CD_'+i,key=h[k+'NAME'],value=h.get(k+'VALUE','')))
        hk[i]=(obj,sky[0] if sky else '',{h[k+'CATG']:(h[k+'NAME'],h.get(k+'DATAMD5','')) for k in key('CAL')})
    m=[];a=[]
    for row in rows0:
        if row['role']=='sky':continue
        raw=row['raw'];b=row['block'];i=seen.get(raw,used[b]);ref='CD_'+i
        obj,sky,assoc=hk[i]
        if raw not in seen:
            assert b in ('3407457','3672072','3670798'),b
            sky=''
        a.append(dict(hd='cd',night=row['night'],block=b,role=row['role'],ix=len(a),reference=ref,
                      raw=raw,sky=sky,n_raw=len(obj) if raw in seen else 0,
                      pipeline='gravity/1.9.7',category=cat[raw],header_match=int(raw in seen)))
        found={r['category']:r['product'] for r in dep if r['raw']==raw}
        if raw not in seen:
            assoc={k:('','') for k in found}
        if set(assoc)-set(found)=={'EOP_PARAM'}:
            # The Oct 2023 swapped products name an Earth orientation
            # table instead of DARK, and contain a simultaneous sky.
            assert sky and cat[raw]=='DUAL_CAL_RAW'
            eop=[k for k,r in masters.items() if r['category']=='EOP_PARAM']
            assert len(eop)==1
            found['EOP_PARAM']=eop[0]
        assert not set(assoc)-set(found) and (not set(found)-set(assoc) or
             (set(found)-set(assoc)=={'DARK'} and sky)),(raw,set(found),set(assoc))
        for c,(name,md) in assoc.items():
            m.append(dict(reference=ref,raw=raw,category=c,selected=found[c],
                          archived_name=name if raw in seen else '',archived_md5=md if raw in seen else ''))
    assert len(a)==24
    write(D/'cd_recipe_associations.csv',a)
    write(D/'cd_recipe_parameters.csv',params);write(D/'cd_recipe_masters.csv',m)
    print(len(a),'sources. Directly referenced:',len(seen),'exposures. Total GB',sum(int(x['bytes']) for x in rows0)/1e9)
if __name__=='__main__':main()
