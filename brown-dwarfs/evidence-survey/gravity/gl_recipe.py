"""Public 112.26Z1.001 Gl 229 Ba+Bb data. One repeat epoch and two new epochs.
Use the current GRAVITY 1.9.7 calibrated masters with the 1.9.7 medium-resolution
recipe parameters. Verify the matched April epoch against Zenodo 13851639.
"""
from manifest import association
from verify_raw import *
def main():
    science=[];masters={};deps=[];ass=[];sel=[]
    for r in rows(D/'gl229_raw.csv'):
        if r['instrument']!='GRAVITY' or float(r['mjd_obs'])<60429:continue
        raw=r['dp_id'];a,url=association(raw)
        this=next(m for m in a if m.get('semantics')=='#this')
        assert this['access_url'].endswith('/'+raw) and r['prog_id']=='112.26Z1.001'
        role='sky' if 'SKY' in r['dp_type'] else 'binary'
        night=int(float(r['mjd_obs']))
        science.append(dict(night=night,raw=raw,role=role,block=r['ob_id'],date_release=r['release_date'],
                    exposure=r['exposure'],category=this['eso_category'],bytes=this['content_length'],
                    details=this['description'],selector=url,access=this['access_url']))
        for m in a:
            if m.get('semantics')!='#calibration':continue
            key=m['access_url'].rsplit('/',1)[1]
            v=dict(product=key,category=m['eso_category'],bytes=m['content_length'],access=m['access_url'])
            assert masters.setdefault(key,v)==v
            deps.append(dict(raw=raw,night=night,**v))
    assert len(science)==23 and sum(r['role']=='binary' for r in science)==16
    params=[dict(r,reference='Gl229_197') for r in rows(D/'206c_recipe_parameters.csv') if r['reference']=='H206c_160']
    assert len(params)>40
    # Match the published 1.6.6 April reduction on acquisition-camera use.
    # Closure phase is independent of the common pointing phase gradient.
    for p in params:
        if p['key']=='reduce-acq-cam':p['value']='FALSE'
    for s in science:
        if s['role']=='sky':continue
        group=[r for r in science if r['block']==s['block']]
        j=group.index(s)
        # Two objects per subsequent sky. The last two Feb spectra reuse
        # the preceding sky, as no later one exists in their observation.
        skies=[r for r in group[j+1:] if r['role']=='sky'] or [r for r in group[:j] if r['role']=='sky'][::-1]
        sky=skies[0]['raw']
        raw=s['raw']
        assert s['category']=='DUAL_SCI_RAW'
        cal=[m for m in deps if m['raw']==raw and m['category']!='DIAMETER_CAT']
        assert len(cal)==9,(s,len(cal))
        ass.append(dict(hd='gl',night=s['night'],block=s['block'],role=s['role'],ix=len(ass),reference='Gl229_197',
                      raw=raw,sky=sky,n_raw=1,pipeline='gravity/1.9.7',category=s['category'],test=int(s['night']==60429)))
        for m in cal:
            sel.append(dict(reference='Gl229_197',raw=raw,category=m['category'],selected=m['product'],archived_name='',archived_md5=''))
    for n,t in [('sciencegl',science),('calibrationsgl',list(masters.values())),('dependenciesgl',deps),
                ('gl_recipe_associations',ass),('gl_recipe_parameters',params),('gl_recipe_masters',sel)]:
        write(D/(n+'.csv'),t)
    print(len(masters),'masters;',len(ass),'science;',sum(float(s['bytes']) for s in science)/1.e9,'GB')
if __name__=='__main__':main()
