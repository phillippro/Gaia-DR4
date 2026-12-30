"""Freeze the recipe, parameters and associations from 39 Phase 3 products.
Header-only replay on the checksummed prefixes; no approximating the sky from its date.
"""
from verify_raw import *
from collections import Counter
def plan(c=False):
    cfg={'4747':(list(range(26,44))+list(range(114,132)),Path(os.environ.get('BD_OIFITS',D/'archive'))),
         '206':([157,158,159],Path(os.environ.get('BD_G206',D/'archive206')))}
    if c:cfg={'206c':(list(range(160,166)),cfg['206'][1])}
    plans=[];masters=[];parameters=[]
    for tag,(ids,src) in cfg.items():
        raw={r['raw']:r for r in rows(D/('science'+tag+'.csv'))}
        obs=[k for k,r in raw.items() if r['role']!='sky']
        master=rows(D/('dependencies'+tag+'.csv'))
        bykey={(a['raw'],a['category']):a['product'] for a in master}
        seen=[]
        for i in ids:
            h=fits.getheader(src/(str(i)+'.fits'))
            p='ESO PRO REC1 '
            assert h[p+'PIPE ID']=='gravity/1.9.7'
            def selected(kind):return [k[:-4] for k in h if k.startswith(p+kind) and k.endswith(' NAME')]
            files=[(h[k+'NAME'].replace('.fits',''),h[k+'CATG']) for k in selected('RAW')]
            sci=list(dict.fromkeys(x for x,a in files if a=='DUAL_SCI_RAW'))
            sky=list(dict.fromkeys(x for x,a in files if a=='DUAL_SKY_RAW'))
            assert len(sky)<=1 and sci
            a='H'+tag+'_'+str(i)
            for k in selected('PARAM'):
                parameters.append(dict(reference=a,key=h[k+'NAME'],value=h.get(k+'VALUE','')))
            for s in sci:
                row=raw[s];seen.append(s)
                q=dict(hd=tag,night=row['night'],block=row['block'],role=row['role'],ix=obs.index(s),reference=a,raw=s,sky=sky[0] if sky else '',n_raw=len(sci),pipeline=h[p+'PIPE ID'])
                plans.append(q)
                for k in selected('CAL'):
                    cat=h[k+'CATG'];product=bykey[(s,cat)]
                    masters.append(dict(reference=a,raw=s,category=cat,selected=product,
                                 archived_name=h[k+'NAME'],archived_md5=h.get(k+'DATAMD5','')))
        assert sorted(obs)==sorted(seen)
    for label,content in [('associations',plans),('masters',masters),('parameters',parameters)]:
        write(recipe('206c' if c else '206',label),content)
    print(len(plans),len(masters),len(parameters))
    print('sky',Counter((r['hd'],r['role'],bool(r['sky'])) for r in plans))
    vals={}
    for r in parameters:vals.setdefault(r['key'],set()).add(r['value'])
    print('variable parameters',[(k,l) for k,l in vals.items() if len(l)>1])
if __name__=='__main__':plan('--c' in __import__('sys').argv)

