"""Freeze Phase 3 provenance and optional CalSelector inventory.
No fiber prediction, telescope command or provisional peak is astrometry.
'SPLIT' observations require separate polarized reduction.
"""
from manifest import *
from groups import groups
from astropy.io import fits
import os,math
tags={'984':['59454','59876','60991'],'72946':['60023','59244','59604'],
      '13724':['60131','60132','60154','59840'],'gqlup':['59805'],'190406':['59827','60146','60176']}
# Additional controls at distinct published epochs. HD 206893 c had
# multiple offset search fields. At MJD 59454 only the (-55,-50) field
# brackets both candidate locations within 40 mas of the fiber centre.
# The final 60834 c frame is unbracketed, so omit it. Reuse on-axis
# references within the same observing sequence.
tags.update(b206=['59453','60834'],c206=['59454','60834','60462','60465'])
groups.update({
 'b206_59453':([30,35,40,46],[29,34,39,44,45,50],[17.,201.]),
 'c206_59454':([54,58,62,66,70],[51,55,59,63,67,71],[-55.,-50.]),
 'b206_60834':([279,284],[278,280,283,285],[-170.4,112.1]),
 'c206_60834':([281,286],[280,282,285,287],[-78.15,62.39]),
 # Compare the two repeated 2024 pointings with identical optics.
 # The fourth integration on the first night has no later reference.
 'c206_60462':([213,215,217],[212,214,216,218],[46.,42.]),
 'c206_60465':([221,223,225,227],[220,222,224,226,228],[46.,42.])
})
src=Path(os.environ.get('BD_OIFITS',D/'archive'))
def unpack(tag):
    out=[];params=[];m=[];seq={};i=0
    for night in tags[tag]:
        off,on,base=groups[tag+'_'+night]
        for j in sorted(off+on):
            root=Path(os.environ.get('BD_G206',D/'archive206')) if tag in ('b206','c206') else src
            fn=root/('%d.fits'%j)
            h=fits.getheader(fn);p='ESO PRO REC1 '
            ph=h[p+'PIPE ID']
            assert ph=='gravity/1.9.7'
            ref='H'+tag+'_'+str(j)
            def selected(k):return [a[:-4] for a in h if a.startswith(p+k) and a.endswith(' NAME')]
            z=[(h[k+'NAME'].split('.fits')[0],h[k+'CATG']) for k in selected('RAW')]
            sci=list(dict.fromkeys(x for x,a in z if a=='DUAL_SCI_RAW'))
            sky=list(dict.fromkeys(x for x,a in z if a=='DUAL_SKY_RAW'))
            rollover=(tag=='j206' and night=='59504' and j in range(101,105) and
                      59503.95<float(h['MJD-OBS'])<59504. and str(h['ESO OBS ID'])=='3183246')
            assert len(sky)<=1 and sci and (int(h['MJD-OBS'])==int(night) or rollover),(j,sky,sci,night)
            nt=h.get('ESO OBS ID')
            for v in selected('PARAM'):
                params.append(dict(reference=ref,key=h[v+'NAME'],value=h.get(v+'VALUE','')))
            if sky:
                seq[sky[0]]=dict(night=night,role='sky',block=nt)
            for raw in sci:
                role='off_axis' if j in off else 'on_axis'
                if raw in seq:
                    assert any(r['raw']==raw and r['role']==role and r['reference']==ref for r in out)
                    continue
                seq[raw]=dict(night=night,role=role,block=nt)
                out.append(dict(hd=tag,night=night,block=nt,role=role,ix=i,reference=ref,raw=raw,sky=sky[0] if sky else '',
                    n_raw=len(sci),pipeline=ph,polarization=h['ESO INS POLA MODE'],offset_e=h['ESO INS SOBJ X'],offset_n=h['ESO INS SOBJ Y']))
                i+=1
                for c in selected('CAL'):
                    m.append(dict(reference=ref,raw=raw,category=h[c+'CATG'],archived_name=h[c+'NAME'],archived_md5=h.get(c+'DATAMD5','')))
    save(tag+'_recipe_associations',out);save(tag+'_recipe_parameters',params);save(tag+'_cal_source',m)
    save(tag+'_raw_needed',[dict(raw=k,**r) for k,r in sorted(seq.items())])
    return seq,m
def collect(tag,night=None):
    def get(k):return list(csv.DictReader(open(D/(tag+'_'+k+'.csv'))))
    seq=get('raw_needed');sources=get('cal_source');rows=[];masters={};counts=defaultdict(int);deps=[];lookup={}
    for r in seq:
        k=r['raw']
        a,url=association(k)
        if not a:continue
        item=next(d for d in a if d['semantics']=='#this')
        assert item['ID'].split('?')[-1]==k
        rows.append(dict(**r,category=item['eso_category'],bytes=item['content_length'],details=item['description'],selector=url,access=item['access_url']))
        for z in a:
            if z['semantics']!='#calibration':continue
            key=z['access_url'].split('/')[-1];cat=z['eso_category']
            rec=dict(product=key,category=cat,bytes=z['content_length'],access=z['access_url'])
            assert masters.setdefault(key,rec)==rec
            counts[key]+=1;deps.append(dict(raw=k,night=r['night'],**rec))
            lookup[(k,cat)]=key
    if not rows:raise RuntimeError('No selectors')
    save('science'+tag,rows);save('dependencies'+tag,deps)
    save('calibrations'+tag,[dict(**r,uses=counts[k]) for k,r in sorted(masters.items())])
    links=[];bad=[]
    for row in sources:
        n=(row['raw'],row['category'])
        if n in lookup:links.append(dict(**row,selected=lookup[n]))
        else:bad.append(n)
    if links:save(tag+'_recipe_masters',links)
    print(tag,len(rows),len(seq),len(masters),'matches',len(links),'missing',len(bad),bad[:1])
    for night in tags[tag]:
        for role in ['on_axis','off_axis','sky']:
            r=[int(a['bytes']) for a in rows if a['night']==night and a['role']==role]
            if r:print(night,role,len(r),sum(r)//1000000)
if __name__=='__main__':
    for tag in sys.argv[2:]:
        if tag not in tags:continue
        if sys.argv[1]=='plan':
            r,m=unpack(tag);print(tag,len(r),len(m),flush=True)
        else:collect(tag)
