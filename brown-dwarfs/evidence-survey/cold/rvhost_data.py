"""Independent checks of the archival velocities of four more field stars.

Local velocities saved as differential values never provide absolute zero
points. The corresponding observing epochs appear once, even if there
are additional pipeline values for the same spectrum.
"""
from select_list import P,S,rd,save
from pathlib import Path
import sys,hashlib,csv,math
from collections import Counter
u=P/'data/surveys';out=P/'esovel'
L=Path(sys.argv[1])if len(sys.argv)>1 else S/'../../../../dwarfs/data/combined'
hist=[];rows=[];alt=[]
def history(f,url=''):
    d=f.read_bytes()
    hist.append(dict(file=str(f.relative_to(L) if f.is_relative_to(L) else f.relative_to(P)),bytes=len(d),sha256=hashlib.sha256(d).hexdigest(),url=url))
    return d.decode().splitlines()
def local(name,suff):
    a=history(L/name/(name+'_'+suff))
    return [dict(zip(a[0].split(),map(float,g.split()))) for g in a[1:] if g.strip()]
def sop():
    d=history(u/'dalal21.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A+A/651/A11')
    for site,tab,n in [('PRE','sophiem',11),('POST','sophiep',6)]:
        r=local('HD8291','SOPHIE'+site+'.dat')
        tabname='';cat=[]
        for line in d:
            if line.startswith('#Name:'):tabname=line.split('/')[-1]
            if line.startswith('HD 8291')and tabname==tab:cat.append(list(map(float,line.split()[2:])))
        assert len(cat)==n==len(r)
        for (t,y,s,a,b),m in zip(cat,r):
            assert abs(t+24.e5-m['BJD'])<1.e-8 and abs((y-cat[0][1])*1.e3-m['RV'])<1.e-6
            assert abs(s*1.e3-m['eRV'])<1.e-7 and a==m['FWHM'] and b==m['BIS']
            # The archive and derivative files have a signed FWHM and
            # ~7.7 km/s BIS for HD 8291. Do not use these diagnostics.
            assert abs(a)<.2 and b>7.
            rows.append(dict(key='w07',site='S'+site,src='SOPHIE_'+str(t),bjd=t+24.e5,rv=y*1.e3,err=s*1.e3,exposure=0.,timing='BJD',mask='',code='Dalal21'))
    for i,(k,id,n)in enumerate([('w20','HIP065121',21),('w27','HIP088217',2)]):
        x=history(u/f'rvstd{i}.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A+A/616/A7/rvstdmes&ID='+id+'&-out.max=200')
        t=[r.split()for r in x if r.startswith(id)]
        m=local(id.replace('HIP0','HIP'),'SOPHIE.dat')
        assert len(m)==n==len(t)
        for (_,site,date,y,s,mask,num),a in zip(t,m):
            jd=float(date)+24.e5
            assert site=='S' and a['BJD']==jd
            # The old corrected and reference velocities have a common
            # origin, but the corrections are time dependent. Use the
            # published rows with independent pre/post constant terms.
            rows.append(dict(key=k,site='SPRE' if jd<2455730. else 'SPOST',src='SOPHIE_'+num,bjd=jd,rv=float(y)*1.e3,err=float(s)*1.e3,exposure=0.,timing='JD_day',mask=mask,code='Soubiran18',
                             differential=a['RV'],differr=a['eRV']))
def keck():
    r=local('HIP88217','KECK.vels')
    lines=history(L/'HIP88217/HIP88217_activity_HIRES_Teklu2025.tsv')
    other=list(csv.DictReader(lines,delimiter='\t'))
    assert len(r)==len(other)==68
    for x,a in zip(r,other):
        b=x['BJD'];y=float(a['RV_uncorrected_m_s']);s=float(a['eRV_uncorrected_m_s'])
        c=float(a['NZP_correction_m_s']);e=float(a['eNZP_m_s'])
        assert abs(b-float(a['BJD']))<1.e-6
        assert abs(y-c-x['RV'])<.002 and abs(math.hypot(s,e)-x['eRV'])<.002
        rows.append(dict(key='w27',site='K1'if b<2453235. else 'K2',src=a['koaid']if a['koaid']!='NA'else 'HI_BJD_'+a['BJD'],bjd=b,rv=x['RV'],err=x['eRV'],exposure=x['ObsTime'],
                    timing='BJD',mask='',code='HIRES',sindex=x['Sindex'],halpha=x['Halpha'],RHKp=a['RHKp'],nzp=c,unc=y,unc_err=s))
def ser():
    for key,name,n in [('w07','HD8291',7),('w25','GJ618.1',24)]:
        rows=local(name,'HARPSpre.dat')
        x=[r for r in rd(out/'velocities.csv')if r['key']==key]
        assert n==len(x)==len(rows)
        for a in rows:
            dt=lambda r:(float(r['bjd'])-a['BJD'])*86400.
            r=min(x,key=lambda t:abs(dt(t)))
            assert abs(dt(r))<.5 and abs(a['BIS']-float(r['bis']))<1.e-6
            alt.append(dict(key=key,src=r['src'],ser=a['RV'],ser_err=a['eRV'],dt=dt(r),bis=a['BIS'],act=a['Halpha'],na=a['NaD1'],crx=a['CRX']))
    assert len(set(t['src']for t in alt))==len(alt)
sop();keck();ser()
assert len(set(t['src']for t in rows))==len(rows)
save(out/'survey.csv',rows,list(dict.fromkeys(k for r in rows for k in r)))
save(out/'sources.csv',hist)
save(out/'alt.csv',alt)
print(len(rows),Counter((r['key'],r['site'])for r in rows),len(alt))

