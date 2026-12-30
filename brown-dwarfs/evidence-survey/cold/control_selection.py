"""Reference stars for tests of the HD 164507 B cadence and period.

Only angular distance and G and G−RP enter selection. Ignore RUWE,
astrometric quality, orbit class, the frequency and the available scans.
"""
from select_list import *
import math
W=P/'windows'
def sep(q,b):
    r,s,t,u=map(math.radians,[float(x[k])for x in [q,b]for k in ['ra','dec']])
    return math.degrees(2.*math.asin(math.sqrt(math.sin((u-s)/2.)**2+math.cos(s)*math.cos(u)*math.sin((r-t)/2.)**2)))
def plan():
    sid=next(x['b_id']for x in rd(P/'targets.csv')if x['key']=='w27')
    tab=rd(W/'colour27.csv')
    a,=[x for x in tab if x['source_id']==sid]
    stars=[]
    for z in tab:
        if z==a:continue
        dm=float(z['phot_g_mean_mag'])-float(a['phot_g_mean_mag'])
        dc=dm-float(z['phot_rp_mean_mag'])+float(a['phot_rp_mean_mag'])
        assert abs(dm)<.55001 and abs(dc)<.37001 and sep(a,z)<.50001
        stars.append(dict(**z,distance=sep(a,z),dG=dm,dC=dc))
    stars.sort(key=lambda x:(x['distance'],x['source_id']))
    targets=stars[:96]
    assert len({r['source_id']for r in targets})==96
    for j,x in enumerate(targets):x['rank']=j+1
    save(W/'comparison.csv',targets)
    calls=[]
    for i in range(0,len(targets),8):
        ids=','.join(x['source_id']for x in targets[i:i+8])
        url='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&RELEASE=Gaia+DR4&ID='+ids+'&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
        calls.append(dict(file='control_%02d.vot'%(i//8),ids=ids,url=url))
    save(W/'control_fetch.csv',calls)
    print(len(tab),targets[0]['distance'],targets[-1]['distance'])
if __name__=='__main__':plan()
