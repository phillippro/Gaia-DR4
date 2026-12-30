"""Select local comparison stars before examining their images.
No cuts on RUWE, variability, measured multiplicity or residuals.
"""
from control_selection import *
from urllib.parse import quote
def select():
    targets={r['key']:r for r in rd(P/'targets.csv')}
    fields=[];calls=[];files=[]
    for code,count,num in [('A33',32,4),('B33',32,4),('A34',20,2)]:
        tab=rd(W/f'psf{code}.csv')
        s=code[0].lower();key='w'+code[1:]
        target=targets[key][s+'_id']
        ids=[r[letter+'_id']for r in targets.values()for letter in 'ab']
        origin,=[x for x in tab if x['source_id']==target]
        options=[]
        for t in tab:
            if t['source_id']in ids:continue
            d=sep(t,origin)
            m=float(t['phot_g_mean_mag'])-float(origin['phot_g_mean_mag'])
            c=m-float(t['phot_rp_mean_mag'])+float(origin['phot_rp_mean_mag'])
            r=dict(field=code,distance=d,dmag=m,dcol=c,
                    metric=math.sqrt((d/(.65 if code=='A34'else 1.))**2+(m/.75)**2+(c/.23)**2),**t)
            options.append(r)
        options.sort(key=lambda r:r['metric'])
        use=options[:count]
        assert len(use)==count
        for i,r in enumerate(use):
            r['order']=i;fields.append(r)
        for i in range(0,count,num):
            group=use[i:i+num]
            q=','.join(t['source_id']for t in group)
            url='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_IMAGE&RELEASE=Gaia+DR4&ID='+q+'&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
            calls.append(dict(file=f'kernel_{code}_{i//num:02d}.vot',ids=q,url=url))
        f=W/f'psf{code}.adql'
        files.append(dict(field=code,stars=len(tab),target=target,selected=count,
                  url='https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY='+quote(f.read_text().strip(),safe='')))
    assert len(set(r['source_id']for r in fields))==len(fields)
    save(W/'psf_stars.csv',fields);save(W/'psf_calls.csv',calls);save(W/'psf_cones.csv',files)
if __name__=='__main__':select()
