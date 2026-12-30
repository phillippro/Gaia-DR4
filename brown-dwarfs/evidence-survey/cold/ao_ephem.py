"""Collapse filters and detector frames to one position per instrument night.

No independent votes from the same pixels. Keep raw widths and alternative
centroids. Flatten all angles to the north-west component, the fainter in
the optical and K light and the direction continued by the later images.
"""
from select_list import *
from statistics import median,pstdev
from collections import defaultdict
import math
A=P/'ao'
def extract():
    z=[];files=[];aux=[]
    for camera in ['w02pc','w02w']:
        f=rd(A/f'{camera}_relative.csv')
        files.extend(f)
    groups=defaultdict(list)
    for r in files:
        groups[r['date'],r['cam'],r['filter'],r['model']].append(r)
    for tags,g in sorted(groups.items()):
        date,cam,band,model=tags
        good=[r for r in g if float(r['snr'])>=8. and float(r['similar'])>.35 and
                float(r['shift'])<2.5 and float(r['dev'])<2. and int(r['ok'])]
        if not good:continue
        d=dict(key='w02',date=date,cam=cam,band=band,model=model,nfit=len(g),n=len(good),
            use=int((cam=='wide'and band=='K'and model=='dual')or(cam=='pc'and band=='F814W'and model=='area')))
        for k in 'E N mjd sep theta dmag sep_raw theta_raw snr w shift'.split():
            v=[float(r[k])for r in good];d[k]=median(v);d['sd_'+k]=pstdev(v)
        d['dm_pos']=sum(float(r['dmag'])>0 for r in good)
        z.append(d)
        if d['use']:aux+=good
    save(A/'bc_cam.csv',z)
    e=[r for r in z if r['use']]
    assert len(e)==9
    for f in e:
        q=[r for r in z if r['date']==f['date']and r['cam']==f['cam']and r['band']==f['band']]
        variants={r['model']:r for r in q}
        x,y=f['E'],f['N'];sep=math.hypot(x,y)
        f['sep_med']=f['sep'];f['theta_med']=f['theta']
        f.update(sep=sep,theta=math.degrees(math.atan2(x,y))%360.,series='H'if f['cam']=='pc'else 'K')
        # Envelope for broad cores and testing effect of the chosen model.
        for k in ('free','soft','core','moffat','area'):
            if k in variants:
                a=variants[k];f[k+'_e']=a['E'];f[k+'_n']=a['N'];f[k+'_sep']=a['sep']
        assert f['dm_pos']>.5*f['n']
        print(f['date'],f['n'],*[round(f[k],3)for k in ('sep','theta','dmag','free_sep')])
    c=sorted([r for r in rd(D/'environment.csv')if r['parent_source_id']=='6326753222355963008'],key=lambda r:float(r['phot_g_mean_mag']))
    assert len(c)==2
    def diff(key):return float(c[1][key])-float(c[0][key])
    def sigma(key):return math.hypot(*[float(r[key+'_error'])for r in c])
    east=diff('ra')*3.6e6*math.cos(math.radians(float(c[0]['dec'])))
    north=diff('dec')*3.6e6
    rows=[dict(key='w02',date='J2017.5',mjd=2455197.5+7.5*365.25-2400000.5,E=east,N=north,sep=math.hypot(east,north),
          theta=math.degrees(math.atan2(east,north))%360.,dmag=diff('phot_g_mean_mag'),series='G',cam='environment',band='G',model='catalog',
          B=c[0]['source_id'],C=c[1]['source_id'],pmE=diff('pmra'),pmN=diff('pmdec'),dp=diff('parallax'),
          eE=sigma('ra'),eN=sigma('dec'),ePME=sigma('pmra'),ePMN=sigma('pmdec'),ep=sigma('parallax'))]
    print(rows[0])
    allrows=e+rows
    save(A/'bc_epoch.csv',allrows,list(dict.fromkeys(i for r in allrows for i in r)))
if __name__=='__main__':extract()
