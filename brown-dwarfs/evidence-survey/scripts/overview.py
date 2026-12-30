"""28-system navigational index. Read the detailed likelihood and numerical checks
from each source table. The entries use different prior volumes and target selections.
Never multiply these factors, or treat them as independent samples of a population."""
from robust_summary import *
def records():
    rows=[]
    def get(k,**labels):
        d=[r for r in read('results/'+k+'.csv') if all(r[a]==str(b) for a,b in labels.items())]
        assert len(d)==1,(k,labels,len(d))
        return d[0]
    def keep(id,name,kind,duration,A,B,a,b,c,definition,src,why,**extra):
        z=dict(id=id,system=name,sample=kind,period_days=duration,Gaia_A=int(A),Gaia_B=int(B),
          A0=float(a),B0=float(b),AB_A=float(c) if c else None,definition=definition,source='results/'+src+'.csv',note=why)
        assert (D/z['source']).is_file() and name not in [r['system'] for r in rows]
        z.update(extra);rows.append(z)
    for r in read('results/all_targets.csv'):
        k=r['id'];a,b,c=(r[x] for x in ('BF_A0','BF_B0','BF_AB_A'))
        method=r['method'];src='all_targets'
        message='Reference search'
        if int(r['nB'])<=2:message='Two imaging dates'
        if k=='206893':
            t=get('map_odds',key='marginal',case='dense')
            a,b,c=(t[x] for x in ('BF_A0','BF_B0','BF_AB_A'))
            method='Three GRAVITY fields, with known c';src='map_odds';message='Replaces the sensitive July epoch'
        if k=='4747':
            t=get('map_odds',key='cal',case='dense')
            a,b,c=(t[x] for x in ('BF_A0','BF_B0','BF_AB_A'))
            method='Three GRAVITY fields';src='map_odds';message='Checks on neighbouring dates'
        if k=='42581':message='Initial screen only. B is a known binary'
        if k=='4113':message='C is the target. Includes the established Ab planet'
        if k=='13724':message='Reference set before adding GRAVITY'
        if k=='gqlup':message='Includes velocities of B'
        if k=='hd1160':message='Includes the resolved third component'
        keep(k,r['name'],'Imaging','10–1000',r['GaiaA'],0,a,b,c,method,src,message,ref_B0=r['BF_B0'],ref_AB_A=r['BF_AB_A'])
    def addcd(tag):
        return get('cd24_odds',data=tag,nlaws='7')
    z=addcd('rawunionSpline')
    keep('cd','CD−35 2722','Resolved','10–800',84,16,z['BF_A0'],z['BF_B0'],z['BF_AB_A'],
         'Joint template, 24 distinct nights','cd24_odds','Previously reported signal. Reductions differ')
    y=get('scr_odds',case='main',method='bridge')
    keep('scr','SCR J1845−6357','Resolved','10–300',y['n_A'],y['n_B'],*[exp(float(y[x])) for x in ('lnA0','lnB0','lnAB_A')],
       'Both Gaia tracks plus imaging and velocities','scr_odds','72-day interval examined separately')
    for k,title,note in [('al189','AL 189','Large, slow signal. Binary and calibration tests'),('k1','Königstuhl 1','At the stellar mass boundary. Sensitive to period range'),
           ('g1048','GJ 1048','Has velocity data for A and B'),('m1510','2M1510','Known inner binary on A')]:
        A,B=(get('wide_gaia',pair=k,mode='standard',body=h)['visits'] for h in 'AB')
        z=get('wide_odds',pair=k,tag='base' if k=='al189' else 'full')
        keep(k,title,'Resolved','300–2000' if k=='al189' else '10–1000',A,B,z['BF_A0'],z['BF_B0'],z['BF_AB_A'],
            'Both Gaia tracks and additional data','wide_odds',note)
    for k,title in [('j1559','J1559+4403'),('j1633','J1633−6808')]:
        counts={(q['nA'],q['nB']) for q in read('results/hierarchy_power.csv') if q['pair']==k}
        (A,B),=counts
        def value(j,m):return get('hierarchy_odds',pair=k,tag='paired',alternative=j,base=m)['ratio']
        keep(k,title,'Resolved','10–1000',A,B,value(1,0),value(2,0),value(3,1),
          'Paired Gaia errors','hierarchy_odds','Known astrometric orbit on A retained')
    assert len(rows)==28 and len({x['id'] for x in rows})==28
    assert sum(x['Gaia_A'] for x in rows)==2350 and sum(x['Gaia_B'] for x in rows)==484
    return rows
if __name__=='__main__':
    from survey_index import run
    run()
