"""Independent RV search and empirical offset checks for HipDR4's five targets.

Run python survey.py --cache /outside/repository/rv-cache --out /tmp/rv-results.
Raw FITS and complete VizieR tables stay in the cache. No credentials required.
"""
import argparse
import hashlib
import io
import json
import re
from pathlib import Path
from urllib.parse import urlencode

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy import units as u

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HIPS = [62350,46754,72933,89558,70253]
RADIUS = 0.01667
ESO = "https://archive.eso.org/tap_obs/"
CADC = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/"
KOA = "https://koa.ipac.caltech.edu/"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
S18 = "J/A+A/616/A7"


def response(name, url, binary=False):
    path = cache / name
    if not path.exists():
        r = requests.get(url,timeout=150)
        r.raise_for_status()
        path.write_bytes(r.content)
    return path.read_bytes() if binary else path.read_text(encoding="utf-8")


def tap(name, service, query):
    url = service + 'sync?' + urlencode(dict(request='doQuery',lang='ADQL',format='csv',query=query))
    text=response(name,url)
    if text.lstrip().startswith('<') or ',' not in text.splitlines()[0]:
        raise ValueError(f'{name} failed. Inspect {cache/name}')
    return pd.read_csv(io.StringIO(text))


def viz(source, full=False):
    key=('all' if full else 'fm')+source.replace('/','_')
    url=VIZ+urlencode({'-source':source,'-out.max':'unlimited' if full else 10000,'-out.all':1})
    blocks=response(key,url).split('#Table')[1:]
    if not blocks:
        raise ValueError(f'No VizieR data for {source}')
    for block in blocks:
        lines=block.split('\nrecno\t',1)[1].splitlines()
        data='recno\t'+lines[0]+'\n'+'\n'.join(lines[3:])
        yield pd.read_csv(io.StringIO(data),comment='#',sep='\t',dtype=str).apply(lambda c:c.str.strip())


def survey_targets():
    t=pd.read_csv(ROOT/'parent.csv').set_index('hip').loc[HIPS]
    t['hd']=pd.read_csv(ROOT/'knownbin/known.csv').set_index('hip').hd.reindex(t.index)
    return t


def survey_s18(t):
    a,b=viz(S18,True)
    if (len(a),len(b))!=(4813,71225):
        raise ValueError("Soubiran release changed or incomplete")
    a=a.set_index('ID')
    a['bv']=pd.to_numeric(a.Bmag,errors='coerce')-pd.to_numeric(a.Vmag,errors='coerce')
    for k in ['RV','e_RV','JD']:
        b[k]=pd.to_numeric(b[k])
    labels={f'HIP{i:06d}':i for i in HIPS}
    used=b[b.ID.isin(labels)].copy()
    used['hip']=used.ID.map(labels)
    for sid in used.ID.unique():
        hip=labels[sid]
        # Verify positional association independently of catalogue source numbering.
        h=t.loc[hip]
        old=a.loc[sid]
        pos=SkyCoord(h.ra*u.deg,h.dec*u.deg)
        ref=SkyCoord(float(old.RA_ICRS)*u.deg,float(old.DE_ICRS)*u.deg)
        assert pos.separation(ref).arcsec<1
    used['inst']=used.Instr.map({'S':'SOPHIE','E':'ELODIE'})
    assert used.inst.notna().all() and not used.duplicated(['inst','Idspec']).any()
    used['jd']=used.JD+2400000
    used['source']=S18+'/rvstdmes'
    used=used.rename(columns={'RV':'rv','e_RV':'err','Idspec':'idspec'})
    used=used.sort_values(['hip','jd'])
    used['rv']=used.rv.map('{:.3f}'.format)
    used['err']=used.err.map('{:.4f}'.format)
    used[['hip','inst','jd','rv','err','idspec','source']].to_csv(out/'extra_rv.csv',index=False)
    print('Soubiran 2018',used.groupby(['hip','inst','Mask']).size())
    # A mask is not a resolution mode. The two date cuts bracket the SOPHIE changes.
    b=b[~b.ID.isin(labels) & (((b.Instr=='S')&(b.Mask=='G2'))|((b.Instr=='E')&(b.Mask=='K0')))].copy()
    check=[]
    for scheme in ['rough_55700','split_55730','three_eras','split_55730_precise']:
        date=55700 if scheme=='rough_55700' else 55730
        grp=np.where(b.JD>=date,'S+','S')
        if scheme=='three_eras':
            grp=np.where((b.JD>=55730)&(b.JD<56274),'S1',grp)
        b['era']=np.where(b.Instr=='S',grp,'E')
        subset=b if not scheme.endswith('_precise') else b[(b.Instr=='E')|b.e_RV.le(.004)]
        tab=subset.groupby(['ID','era']).RV.median().unstack().join(a[['bv']])
        pairs=[('S+','S'),('E','S'),('E','S+')]
        if scheme=='three_eras':
            pairs+=[('S1','S'),('S1','S+'),('E','S1')]
        for m,n in pairs:
            for lo,hi in [(.55,.75),(.45,.85)]:
                y=((tab[m]-tab[n])*1000).loc[tab.bv.between(lo,hi)].dropna()
                check.append([scheme,lo,hi,m,n,len(y),y.median(),1.4826*(y-y.median()).abs().median(),*np.percentile(y,[16,84])])
    cols=['scheme','BVmin','BVmax','first','second','stars','median_ms','scaled_MAD_ms','p16_ms','p84_ms']
    pd.DataFrame(check,columns=cols).to_csv(out/'offsets.csv',float_format='%.3f',index=False)


def catalogues(t):
    checks=[]
    for src in ['J/ApJS/255/8','J/ApJS/210/5/table1','J/AJ/153/208/targets',
                'J/A+A/636/A74/list','J/ApJ/697/544','J/ApJS/141/503','J/A+A/552/A64',
                'J/ApJS/200/15','J/AJ/153/21']:
        a=next(viz(src,src in ('J/ApJS/255/8','J/AJ/153/21')))
        if len(a)>=10000:
            raise ValueError('Truncated table for '+src)
        dec=next(k for k in ['_DE','_DEJ2000','DEJ2000'] if k in a)
        ra=next(k for k in ['_RA','_RAJ2000','RAJ2000'] if k in a)
        sexa=' ' in str(a.iloc[0][ra])
        if sexa:
            pts=SkyCoord(a[ra].tolist(),a[dec].tolist(),unit=(u.hourangle,u.deg))
        else:
            pts=SkyCoord(pd.to_numeric(a[ra],errors='coerce').to_numpy()*u.deg,
                         pd.to_numeric(a[dec],errors='coerce').to_numpy()*u.deg)
        identifiers=set()
        for col in ['Name','SimbadName','AName','CPS','HIP','HD']:
            if col not in a:
                continue
            for label in a[col].dropna():
                label=re.sub(r"\s+", "", label.upper())
                if label.isdigit():
                    if col=="HIP":
                        label="HIP"+label
                    elif col in ("HD","CPS") or src=='J/ApJS/210/5/table1':
                        label="HD"+label
                identifiers.add(re.sub(r"^(HD|HIP)0+",r"\1",label))
        for hip,r in t.iterrows():
            ids={"HIP"+str(hip)}
            if pd.notna(r.hd):
                ids.add("HD"+str(int(r.hd)))
            dist=SkyCoord(r.ra*u.deg,r.dec*u.deg).separation(pts).arcsec
            checks.append([src,hip,len(a),int(np.isfinite(dist).sum()),int((dist<=RADIUS*3600).sum()),np.nanmin(dist),"|".join(sorted(ids & identifiers))])
    f=pd.DataFrame(checks,columns=['source','hip','rows','finite_coordinates','within_60arcsec','nearest_arcsec','aliases'])
    f.to_csv(out/'catalogues.csv',index=False,float_format='%.3f')
    print(f[f.within_60arcsec>0])


def archive(t):
    counts=[]
    for hip,r in t.iterrows():
        # Propagation to J2000 shifts all five stars by less than 6 arcsec.
        r0,d0=round(r.ra,6),round(r.dec,6)
        area=f"INTERSECTS(s_region,CIRCLE('ICRS',{r0:.7f},{d0:.7f},0.01667))=1"
        for key,srv,tbl,fields in [
            ('e',ESO,'dbo.raw','dp_id,object,ra,dec,instrument,dp_type,dp_cat,dp_tech,mjd_obs,exposure'),
            ('er',ESO,'ivoa.ObsCore','dp_id,target_name,s_ra,s_dec,instrument_name,dataproduct_type,t_min,em_res_power'),
            ('cc',CADC,'ivoa.ObsCore','obs_id,target_name,s_ra,s_dec,instrument_name,dataproduct_type,t_min,em_res_power')]:
            cap=100 if key=='cc' else 600
            cond="dataproduct_type='spectrum' AND " if key=='cc' else ''
            cat=tap(key+str(hip),srv,f"SELECT TOP {cap} {fields} FROM {tbl} WHERE {cond}{area}")
            assert len(cat)<cap
            spec=cat[cat.dp_tech.str.contains('SPEC',na=False)] if key=='e' and len(cat) else cat
            if key!='e':
                spec=cat[cat.dataproduct_type=='spectrum']
            counts.append([hip,{'e':'ESO raw','er':'ESO ObsCore','cc':'CADC spectra'}[key],len(cat),len(spec),
                           '|'.join(spec.iloc[:,0].astype(str))])
    regions=[f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra:.6f},{r.dec:.6f},0.01667))" for _,r in t.iterrows()]
    targets=SkyCoord(t.ra.values*u.deg,t.dec.values*u.deg)
    for ins in ['hires','kpf','nirspec']:
        cat=tap('k'+ins,KOA+'TAP/',f'SELECT TOP 1000 koaid,ra,dec,date_obs,object FROM koa_{ins} WHERE '+' OR '.join(regions))
        assert len(cat)<1000
        for hip,s in zip(t.index,targets):
            coh=cat[s.separation(SkyCoord(cat.ra.to_numpy(dtype=float)*u.deg,cat.dec.to_numpy(dtype=float)*u.deg)).arcsec<=RADIUS*3600]
            counts.append([hip,'KOA '+ins,len(coh),len(coh),'|'.join(coh.koaid)])
        if ins in ['hires','kpf']:
            numbers=[62350,46754,72933,89558,70253,126244,111069,166972,131601]
            names=','.join(["'"+p+str(h)+"'" for h in numbers for p in ['HIP','HIP ','HD','HD ','H','']])
            aliases=tap("alias2"+ins,KOA+"TAP/",
                        f"SELECT TOP 1000 koaid,ra,dec,date_obs,object,targname,progid FROM koa_{ins} WHERE targname IN ("+names+")")
            if set(aliases.koaid)-set(cat.koaid):
                raise ValueError("Additional Keck aliases require manual review")
        if ins=='hires':
            assert len(cat)==5
            ids=','.join("'"+v+"'" for v in cat.koaid)
    cols=['hip','archive','total','spectral_products','ids']
    pd.DataFrame(counts,columns=cols).to_csv(out/'archives.csv',index=False)
    raw=tap('raw5',KOA+'TAP/','select koaid,filehand,ra,dec,exptime,object,progid,iodin,iodout,targname from koa_hires WHERE koaid IN ('+ids+')')
    red=tap('red5',KOA+'TAP/','select koaid,filehand,filetype from koa_reduced_data WHERE koaid IN ('+ids+')')
    assert len(red)==0
    audit=[]
    for r in raw.itertuples():
        blob=response(r.koaid,KOA+'cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand='+r.filehand,True)
        info=json.loads(response(r.koaid+'.info',KOA+'cgi-bin/KoaAPI/nph-getL1list?instrument=HIRES&koaid='+r.koaid+'&filehand='+r.filehand))
        h=fits.getheader(io.BytesIO(blob))
        assert h['TARGNAME']==r.targname=='H126244'
        files=[f for group in info['result']['data'] for f in group['lev1files']]
        audit.append([70253,r.koaid,r.progid,r.targname,h['DATE'],h['IODIN'],h['SPECRES'],h['EXPTIME'],h['NAXIS1'],h['NAXIS2'],
                      len(files),sum('.fits' in x.lower() for x in files),hashlib.sha256(blob).hexdigest()])
    fields=['hip','koaid','programme','target','DATE','iodine','resolving_power','exposure_s','width','height','L1_entries','L1_fits','sha256']
    pd.DataFrame(audit,columns=fields).sort_values('koaid').to_csv(out/'hires.csv',index=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--standards-only',action='store_true')
    args=parser.parse_args()
    cache,out=args.cache,args.out
    for p in (cache,out):p.mkdir(parents=True,exist_ok=True)
    t=survey_targets()
    survey_s18(t)
    if not args.standards_only:
        catalogues(t)
        archive(t)
