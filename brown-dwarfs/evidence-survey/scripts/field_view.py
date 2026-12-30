"""Reference star calibration with all trials and flagged sources retained."""
from bright_view import *
ref='cold/near/'
def nss(folder):
    labels=defaultdict(set)
    for table in ('two_body_orbit','acceleration_astro','multiple_orbits'):
        for q in read(folder+'matches_'+table+'.csv'):
            labels[q['source_id']].add(q['solution_type'])
    return {k:'+'.join(sorted(v)) for k,v in labels.items()}
def part(v,q):
    return sorted(v)[round((len(v)-1)*q)]
def cuts(g,key):
    return sum(float(r[key])<.05 for r in g)
def rank(t,g,k):
    sc=float(t[k]);v=floats(g,k)
    n=sum(x>=sc for x in v)
    return dict(target=sc,n=len(g),higher=n,rank=(n+1)/(len(g)+1),
                median=median(v),p90=part(v,.9),max_control=max(v))
def basic():
    v=stack(ref+'field_*.csv');tp=stack(ref+'before/field_*.csv')
    assert len(v)==298 and len({r['source_id']for r in v})==233
    types=nss(ref);d={r['source_id']:r for r in read(ref+'counts.csv')}
    repeats=Counter(r['source_id']for r in read(ref+'repeats.csv'))
    assert len(d)==230 and sum(int(r['kept'])for r in d.values())==15045 and sum(repeats.values())==76
    labels0=group(tp,'field source_id clock')
    dims=Counter();scans=defaultdict(set)
    for r in read(ref+'unique.csv')+read(ref+'targets.csv'):
        code=(r['field'],r['source_id'])
        dims[code]+=1
        scans[code].add(r['transit_id'])
    assert all(len(scans[k])==m for k,m in dims.items())
    rows=[];comp=[];cal=[]
    for r in v:
        s=r['source_id'];k=r['field']
        assert int(r['n'])==dims[k,s] and float(r['qr'])<2.e-6
        assert max(float(r['err'+a])for a in ['010','025','080','200'])<1.e-4
        [before]=labels0[k,s,r['clock']]
        r.update(nss=types.get(s,''),removed=repeats[s],prior_n=before['n'],prior_Z=before['Z025'])
        if not repeats[s]:assert abs(float(r['Z025'])-float(before['Z025']))<1.e-6
        rows.append(r)
    for item,g in labels(rows,'field clock'):
        [t]=[r for r in g if r['target']=='1']
        for mask in ['all','noNSS','single_window']:
            comp0=[r for r in g if r['target']=='0'and (mask=='all'or (not r['nss']if mask=='noNSS'else not r['removed']))]
            a=dict(**item,sample=mask,n=len(comp0),n_target=t['n'],nccds=t['ccd'],sigma=t['med_s'],plain=t['plain'],orbit=t['orbit'],
                   upper=t['orbit95'],lower=t['orbit05'],nss=sum(bool(v['nss'])for v in comp0),
                   low025=cuts(comp0,'low025'),low080=cuts(comp0,'low080'),low200=cuts(comp0,'low200'))
            for k in ('med_s','plain','plain95','orbit','orbit95','loo1','med1','distance','G'):
                h=floats(comp0,k)
                a['med_'+k]=median(h);a['p90_'+k]=part(h,.90)
            cal.append(a)
            for tag in ('010','025','080','200'):
                z=rank(t,comp0,'Z'+tag)
                comp.append(dict(**item,sample=mask,floor=float(tag)/1.e3,**z,F=t['F'+tag],fixed_p=t['p'+tag],alpha=t['alpha'],
                    raw_lo=t['low'+tag],less_p=sum(float(q['p'+tag])<=float(t['p'+tag])for q in comp0)))
    assert len([r for r in rows if r['target']=='0'and r['clock']=='main'])==226
    summary('nearby_sources',rows)
    summary('nearby_noise',cal)
    summary('nearby_rank',comp)
    return rows
def offsets(full):
    orig=stack(ref+'stress*csv')
    x={tuple(r[k]for k in ['source_id','clock','reduction','curve']):r for r in orig}
    ctrl=stack(ref+'tiles/stress*csv')
    assert len(ctrl)==253
    for r in ctrl:
        k=tuple(r[i]for i in ['source_id','clock','reduction','curve'])
        q=x[k];assert abs(float(r['Z025'])-float(q['Z025']))<2.e-6
        if r['clock']=='main':
            assert max(float(r['change'+tag])for tag in ('025','080','200'))<2.e-5
            assert float(r['direct_check'])<2.e-7
        x[k]=r
    rows=list(x.values())
    diag=[]
    for key,g in labels(rows,'field clock reduction curve'):
        [r]=[v for v in g if v['target']=='1']
        a=dict(**key,source_id=r['source_id'],n=r['n'])
        for k in ['offset_rms','pred_rms','usable','minimum','typical','largest','Z025','Z080','Z200','physical025','physical080','physical200','mean_i025']:
            if r.get(k,''):a[k]=r[k]
        diag.append(a)
    contrasts=[]
    for key,g in labels([r for r in rows if r.get('physical025')],'reduction curve'):
        [t]=[v for v in g if v['target']=='1']
        bank=[v for v in g if v['target']=='0']
        if not bank:continue
        for mode in ['all','noNSS']:
            v=[r for r in bank if mode=='all'or not r['nss']]
            for tag in ['025','080','200']:
                q=rank(t,v,'physical'+tag)
                contrasts.append(dict(**key,sample=mode,floor=int(tag)/1000.,**q,
                  i=t['mean_i'+tag],asini=t['asini'],velocity=t['K'],max_error=max(floats(g,'change'+tag))))
    assert len(contrasts)==24
    summary('nearby_corrected',diag)
    summary('hip54597_control_rank',contrasts)
    summary('hip54597_control_stars',[r for r in rows if r['field']=='w14'])
    z=stack(ref+'common*csv')
    assert len(z)==sum(int(r['n'])for r in full if int(r['target'])and r['clock']=='main')==452
    summary('nearby_corrections',z)
def duplicates():
    v=[]
    for label in ['one','other','both','neither']:
        src=stack(prefix+'alloc_'+label+'/score*csv')
        for info,g in labels(src,'key model band'):
            q={k:zrow(v)for (k,),v in group(g,'term').items()}
            m,b=paired(g,'AB','A')[:2]
            assert not q['B']['warning'] and q['B']['reps']==6
            v.append(dict(**info,selection=label,nA=g[0]['nA'],nB=g[0]['nB'],reps=6,B=exp(q['B']['logz']),B_sd=q['B']['sd'],B_ess=q['B']['least_ess'],
                      A=exp(q['A']['logz']),B_if_A=exp(m),paired_sd=b,joint_warning=max(q[k]['warning']for k in ('A','AB'))))
    assert len(v)==8
    summary('window_sensitivity',v)
if __name__=='__main__':
    rows=basic()
    offsets(rows)
    duplicates()
