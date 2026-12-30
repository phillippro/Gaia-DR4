"""Offline release checks. No network or job submission. Standard Python 3.
Run with --local to verify the original project files and Sloan downloads.
Paths are relative to this file. Keep Gaia identifiers as strings.
"""
import argparse,collections,csv,hashlib,math,re,sys,os,io,contextlib
from pathlib import Path
from urllib.parse import urlsplit,unquote
from html.parser import HTMLParser
D=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(D/'scripts'))
def read(path):
    with (D/path).open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
def sha(f):
    z=hashlib.sha256()
    with f.open('rb') as fp:
        for b in iter(lambda:fp.read(1024**2),b''):z.update(b)
    return z.hexdigest()
class Links(HTMLParser):
    def __init__(self):
        super().__init__();self.links=set();self.anchors=set()
    def handle_starttag(self,tag,attrs):
        for k,v in attrs:
            if k in ('href','src') and v:self.links.add(v)
            if k=='id':
                assert v not in self.anchors,('duplicate id',v)
                self.anchors.add(v)
def documents():
    raw=set()
    for f in ['REPORT.md','METHODS.md','README.md','REPRODUCTION.md','SOURCES.md','HOST_SUM.md','RV_PLAN.md']:
        a=(D/f).read_text()
        plain=re.sub(r'```.*?```','',a,flags=re.S)
        raw.update(re.findall(r'\]\(([^)\n]+)\)',plain))
        if f=='METHODS.md':
            q=list(map(int,re.findall(r'^## (\d+)\.',a,re.M)))
            assert q==list(range(1,len(q)+1)) and len(q)>=131
    page=Links();page.feed((D/'REPORT.html').read_text());page.close()
    for link in page.links:
        if link.startswith('#'):assert link[1:] in page.anchors,link
    refs=set()
    for link in raw|page.links:
        u=urlsplit(link)
        if u.scheme:
            assert u.scheme in ('http','https','mailto','data'),link
            continue
        if not u.path:continue
        p=(D/unquote(u.path)).resolve()
        assert D.parent in p.parents,(link,p)
        refs.add(p)
    return refs
def linked():
    files=documents()
    absent=[str(p)for p in files if not p.exists()]
    assert not absent,absent
    pdf=(D/'REPORT.pdf').read_bytes()
    assert pdf.startswith(b'%PDF') and b'%%EOF' in pdf[-50:]
    print('Local report references',len(files),'all present')
def primary():
    table=read('results/overview.csv')
    extra=read('results/overview_blended.csv')
    assert len(table)==len(set(r['system'] for r in table))==len(set(r['id'] for r in table))==89
    ranked=[r for r in table if int(r['scientific_rank'])]
    assert len(ranked)==86 and {r['id'] for r in table if r not in ranked}=={'cd','42581','w30'}
    assert len(extra)==3 and not any(int(r['scientific_rank'])for r in extra)
    ids=[r[k]for r in table+extra for k in ('A_id','B_id') if r[k]]
    assert len(set(ids))==len(ids)==164
    assert all(k.isdigit() and 0<int(k)<2**63 for k in ids)
    for r in table+extra:
        assert bool(r['A_id'])==bool(int(r['Gaia_A'])) and bool(r['B_id'])==bool(int(r['Gaia_B']))
        for k in ('source','ids_source'):assert (D/r[k]).is_file(),r[k]
        for k in ('A0','B0','AB_A'):
            if r[k]:assert 0<float(r[k])<math.inf
            else:assert r['id']=='42581'
    for t in read('results/overview_counts.csv'):
        z=[r for r in table if t['sample']=='All' or t['sample']==r['sample']]
        assert len(z)==int(t['systems'])
        assert sum(bool(r['B_id']) for r in z)==int(t['absolute_both'])
        for k in ('Gaia_A','Gaia_B'):assert sum(int(r[k]) for r in z)==int(t[k])
        assert sum(int(r['scientific_rank'])for r in z)==int(t['ranked'])
    assert sum(int(r['Gaia_A'])+int(r['Gaia_B']) for r in table)==11593
    for col,key in [('B0','gqlup'),('AB_A','al189')]:
        r=max(ranked,key=lambda r:float(r[col]))
        assert r['id']==key
        print(col,r['system'],r[col])
    # Replay the reference-row selection in memory and compare text cells.
    import survey_index as idx
    out={}
    def compare(name,rows):
        stored=read('results/'+name+'.csv')
        assert len(stored)==len(rows)
        for a,b in zip(stored,rows):
            for k in set(a)|set(b):
                v=b.get(k)
                v='' if v is None else str(idx.clean(v))
                assert v==a.get(k,''),(name,a.get('id'),k,a.get(k),v)
        out[name]=len(rows)
    previous=idx.summary;idx.summary=compare
    try:
        with contextlib.redirect_stdout(io.StringIO()):idx.run()
    finally:idx.summary=previous
    assert out['overview']==89
    print('Rebuilt survey index',out)
def rawfiles(local):
    reductions=read('provenance/reductions.csv')
    replay=read('results/gaia_replay.csv')
    assert len(replay)==len(reductions)==21
    for x in reductions:
        k=x['hd']
        assert sha(D/'provenance'/'gaia'/(k+'.xml'))==x['sha256']
        q=read('provenance/gaia/'+k+'_qc.csv')
        assert len(q)==int(x['kept'])==len({r['transit_id'] for r in q})
        assert sum(int(r['n_ccd']) for r in q)==int(x['ccds'])
        assert {r['source_id'] for r in q}=={x['source_id']}
    h,=[r for r in replay if r['key']=='206893']
    assert h['source_id']=='6843672087120107264'
    assert [int(h[k]) for k in ['raw','accepted_strict','ccd_strict','overlap','gaia_rvs']]==[96,56,476,56,51]
    assert float(h['y_diff_max'])<.0002
    print('Gaia source hashes, unique visits and CCD counts',len(reductions))
    if local:
        for table in ('additional_sources','local_sources'):
            for r in read('provenance/'+table+'.csv'):
                p=D.parents[3]/r['source']
                assert p.stat().st_size==int(r['size']) and sha(p)==r['sha256'],p
        s=[r for name in ('sdss_files','sdss_field_files','sdss_op_files') for r in read('results/'+name+'.csv')]
        for r in s:
            p=D/'cold'/'data'/'sloan'/r['file']
            assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],p
        print('Verified original input hashes and',len(s),'Sloan records',len(set(r['file']for r in s)),'distinct files')
def mathchecks():
    for name in ('math','cluster_math','link_math','recheck'):
        rows=read('validation/'+name+'.csv')
        assert len({r['hd']for r in rows})==len(rows)==(15 if name=='recheck' else 6)
        limits={'max_pred_delta':1e-8,'old_chi_diff':2e-5,'dense_logL_diff':2e-5,'logdet_diff':1e-6}
        for r in rows:
            assert all(0<=float(r[k])<v for k,v in limits.items()),(name,r)
        print(name,len(rows),'max abs dense logL error',max(float(r['dense_logL_diff']) for r in rows))
def observing():
    z=read('results/cd_risk_tested.csv')
    assert len(z)==404 and len(read('results/cd_risk_summary.csv'))==54
    v=read('spectral/profiles/risk/checks.csv')
    assert len(v)==2020 and max(float(r['max_error'])for r in v)<1.e-7
    for r in z:
        assert 0<=float(r['peak_false'])<=float(r['peak_endpoint'])<=1
        assert 0<=float(r['target'])<=float(r['endpoint'])<=1
    print('Forecast checks',len(v),'settings',len(z))
def campaign():
    for f,n in [('cd_sum_conditional',1998),('cd_sum_unknown',540),('cd_precision_summary',144),
                  ('cd_precision_scenarios',3312),('cd_sum_weights_summary',396),('cd_sum_weight_runs',990),
                  ('sum14_draws',72),('sum14_modes_alternate',14),('sum14_modes_summary',1764)]:
        assert len(read('results/'+f+'.csv'))==n,f
    w=read('results/cd_sum_weights.csv')
    assert len(w)==350 and sum(int(t['points'])for t in w)==6166377
    assert max(float(t['check']or 0)for t in w)<9.e-11
    all_epochs=read('results/image_epoch_summary.csv')
    cd,=[r for r in all_epochs if r['id']=='cd']
    assert int(cd['nimage'])==5 and 12.23<float(cd['min_days'])<12.24
    z=[r for r in all_epochs if r['id']!='cd']
    assert len(z)==20 and [sum(int(r[k])for r in z)for k in ('nimage','within_day','within_week','within_month')]==[164,0,10,34]
    sets=collections.defaultdict(list)
    for r in read('results/cd_sum_visits.csv'):sets[r['program']].append(int(r['i']))
    assert sets['protected7']==sets['spectral7']==[2,4,6,7,9,12,14]
    t=read('results/sum14_modes_checks.csv')
    assert len(t)==2328 and all(0<=float(r['fp'])<.01 and float(r['train_max'])<=float(r['train_cap'])+1.e-7 for r in t)
    proj=collections.defaultdict(list);dates=collections.defaultdict(list)
    for r in read('tables/sum/modes_project.csv'):
        proj[(r['hd'],r['program'],r['rep'])].append(r)
    for r in read('inputs/sum_dates.csv'):
        dates[r['hd'],r['program']].append(r)
    assert len(proj)==86 and sum(map(len,proj.values()))==1698
    dot=lambda a,b:math.fsum(u*v for u,v in zip(a,b))
    err=0.
    for (k,plan,j),g in proj.items():
        v=dates[k,plan];n=len(v)
        assert n=={'two':12,'three':16}[plan]
        times=[float(r['bmjd']) for r in v];assert sorted(times)==times
        x=[(w-sum(times)/n)/365.25 for w in times]
        H=[[z**p*int(i==a) for z in x for i in (0,1)] for p in range(3)for a in (0,1)]
        H.append([float(r['zero_'+a]) for r in v for a in ('e','n')])
        basis=[]
        for i,q in enumerate(g):
            assert int(q['row'])==i and int(q['df'])==len(g)==2*n-7-int(q['n_modes'])
            assert float(q['train_cap'])==5 and math.isfinite(float(q['mean']))
            u=[float(q['c%02d'%h])for h in range(2*n)]
            assert all(math.isfinite(t)for t in u)
            err=max(err,abs(dot(u,u)-1),max(abs(dot(u,h))for h in H+basis))
            basis.append(u)
    assert err<1.e-9,err
    print('Signed sums, weight replay and projection checks',len(proj),'max residual',err)
    if (D/'results/sum14_blind_power.csv').is_file():
        import blind_table
        blind_table.build()
        import alias_summary,host_summary
        alias_summary.build();host_summary.build()
        new_calendar()
        if (D/'results/example_spectra.csv').exists():
            import examples_table
            examples_table.build()
            import example_span_table
            example_span_table.build()
            alias_summary.build(contrast=True)
            import followup
            followup.build()
            contrast()
def new_calendar():
    dates=collections.defaultdict(list)
    for z in ('sum_dates','sum_extended'):
        for r in read('inputs/'+z+'.csv'):
            dates[r['hd'],r['program']].append(r)
    scores=collections.defaultdict(list)
    for r in read('results/sum14_dates_rank.csv'):scores[r['hd'],r['plan']].append(r)
    assert len(scores)==28 and sum(map(len,scores.values()))==5418
    for (hd,plan),g in scores.items():
        best,=[r for r in g if r['selected']=='1']
        assert float(best['score'])==max(float(t['score'])for t in g)
        for key,idx in [(plan,best['trial']),('span'+plan[-1],'0')]:
            v=dates[hd,key];assert len(v)==16 and all(r['trial']==idx for r in v)
            assert all(float(r['max_sun'])<-18. and float(r['min_alt'])>=(30 if hd=='206505'else 40) for r in v)
            assert all(float(y['bmjd'])-float(x['bmjd'])>=10. for x,y in zip(v,v[1:]))
    proj=collections.defaultdict(list)
    paths=list((D/'tables/sum').glob('alias_*_transform.csv'))
    assert len(paths)==14
    for f in paths:
        for r in read(f):proj[(r['hd'],r['plan'],r['rep'])].append(r)
    assert len(proj)==215,len(proj)
    worst=0.
    for (hd,plan,rep),group in proj.items():
        v=dates[hd,plan]
        assert len(v)==16
        t=[float(r['bmjd'])for r in v]
        x=[(p-sum(t)/16.)/365.25 for p in t]
        basis=[[z**j*int(k==a) for z in x for k in (0,1)]for j in range(3)for a in (0,1)]
        basis.append([float(r['zero_'+a])for r in v for a in ('e','n')])
        for i,q in enumerate(group):
            assert int(q['row'])==i and int(q['df'])==len(group)==25-int(q['n_modes'])
            assert float(q['train_cap'])==5. and math.isfinite(float(q['mean']))
            vec=[float(q['c%02d'%j])for j in range(32)]
            assert all(math.isfinite(e)for e in vec)
            worst=max(worst,abs(sum(e*e for e in vec)-1.),max(abs(sum(a*b for a,b in zip(u,vec)))for u in basis))
            basis.append(vec)
    assert worst<1.e-9,worst
    print('Independent timing designs',len(proj),'max residual',worst)
def contrast():
    dates=collections.defaultdict(list)
    for s in ('sum_dates','sum_extended'):
        for r in read('inputs/'+s+'.csv'):
            if r['hd']=='206893':dates[r['program']].append(r)
    proj=collections.defaultdict(list)
    path='tables/sum/contrast_alias_206893_'
    for r in read(path+'transform.csv'):proj[r['plan'],r['rep']].append(r)
    assert len(proj)==15
    worst=0.
    for (plan,rep),G in proj.items():
        t=[float(r['bmjd'])for r in dates[plan]]
        assert len(t)==16
        x=[(v-sum(t)/16.)/365.25 for v in t]
        basis=[[z**j*int(k==a) for z in x for k in (0,1)]for j in range(3)for a in (0,1)]
        for i,r in enumerate(G):
            assert int(r['row'])==i and int(r['df'])==len(G)==26-int(r['n_modes'])
            v=[float(r['c%02d'%j]) for j in range(32)]
            worst=max(worst,abs(sum(e*e for e in v)-1.),max(abs(sum(a*b for a,b in zip(v,h)))for h in basis))
            basis.append(v)
    assert worst<1.e-9
    for suffix,keys in [('tests','plan rep season star'),('trials','plan rep season star period mass')]:
        def index(p):
            return {tuple(r[k] for k in keys.split()):r for r in read(p+suffix+'.csv')}
        a=index(path);b=index('tables/sum/alias_206893_')
        assert set(a)==set(b)
        for k in a:
            assert all(a[k][q]==b[k][q]for q in (['n','seed','draw_seed']if suffix=='tests'else ['n','kept','matched']))
    curves=read('tables/hostlimits/held_predictions.csv')
    assert len({(v['job'],v['date'])for v in curves})==len(curves)==10176
    for r in curves:
        for axis in ('e','n','rv'):
            assert math.isclose(float(r['b_'+axis])-float(r['a_'+axis]),float(r['rel_'+axis]),abs_tol=1.e-7)
    costs=read('results/example_costs.csv')
    assert len(costs)==50
    for r in costs:
        assert math.isclose(sum(float(r[k])for k in ['images','absolute','velocity','mass','spectrum']),float(r['total']),abs_tol=1.e-6)
    assert len(read('results/contrast_predictions.csv'))==1440
    assert len(read('results/contrast_projection.csv'))==90
    tests=read('results/contrast_sensitivity.csv')
    assert len(tests)==30
    for v in tests:
        p=[float(v['p_'+str(k)])for k in [10,20,30,50,75,100,150]]
        assert 0<=min(p)<=max(p)<=1. and all(a>=b for a,b in zip(p,p[1:]))
    assert len(read('tables/hostlimits/prior_dates.csv'))==576
    print('B minus c and signed sum verified',len(proj),'extra projections, max residual',worst)
def velocities():
    """Reconstruct the velocity contrasts without the simulation code."""
    def rows(s):return read('results/rv_short_'+s+'.csv')
    def near(a,b):
        assert math.isclose(float(a),float(b),rel_tol=2.e-10,abs_tol=2.e-8),(a,b)
    names=set('first second shared split complete omit_1 omit_2 omit_5 omit_7 omit_10 omit_11'.split())
    cfg={v['name']:v for v in rows('designs')}
    assert set(cfg)==names and len(rows('designs'))==11
    labels={'first':20,'second':10,'shared':135,'split':150}
    ranks=rows('ranks')
    assert collections.Counter(r['kind'] for r in ranks)==labels
    assert len({r['visits'] for r in ranks})==len(ranks)==315
    for name in labels:
        options=[p for p in ranks if p['kind']==name]
        winner,=[p for p in options if p['selected']=='1']
        assert winner['visits']==cfg[name]['visits']
        near(cfg[name]['separation100'],max(float(v['separation100']) for v in options))
    predictions={(v['job'],v['date']):float(v['b_rv']) for v in read('tables/hostlimits/held_predictions.csv')}
    controls=[v['job'] for v in read('results/example_spectra.csv') if v['model'] in ('0','A') and v['retained']=='1']
    cases=[v['job'] for v in read('results/example_span.csv') if v['job']!='0' and v['clear_001']=='1']
    assert len(set(controls))==len(controls)==9 and cases==['21','24','47','49']
    dates=rows('dates')
    assert len(dates)==41 and set(v['name'] for v in dates)==names
    timing=[v for v in read('inputs/sum_extended.csv') if v['hd']=='206893' and v['program']=='mix3'][:11]
    for name,r in cfg.items():
        terms=[v for v in dates if v['name']==name]
        assert [v['visit'] for v in terms]==r['visits'].split()
        assert len(terms)==(3 if name in ('first','second','shared') else 4)
        for t in terms:
            assert all(t[k]==timing[int(t['visit'])-1][k] for k in ['utc','season','bmjd','min_alt','max_sun'])
        def w(v):return float(v['coefficient'])
        assert abs(math.fsum(map(w,terms)))<1.e-12
        assert abs(math.fsum(w(v)*float(v['bmjd'])for v in terms))<1.e-8
        offset=math.fsum(w(v)for v in terms if v['season']=='2')
        near(offset,r['offset'])
        if name!='shared':assert abs(offset)<1.e-12
        sigma=math.sqrt(math.fsum(w(v)**2 for v in terms))
        near(sigma,r['scale'])
        def contrast_of(job):return math.fsum(w(v)*predictions[job,v['utc']] for v in terms)
        null=list(map(contrast_of,controls))
        near(min(null),r['lo']);near(max(null),r['hi'])
        for j in cases:near(contrast_of(j),r['case'+j])
        near(min(abs(contrast_of(j)-n)for j in cases for n in null)/(100*sigma),r['separation100'])
    cloud=rows('cloud')
    assert len(cloud)==len({v['job']for v in cloud})==8
    for v in cloud:
        assert v['ok']==v['n']=='2048' and 0<=float(v['tolerance'])<1.e-6
        assert (D/'tables/hostlimits'/('rv_run_'+v['job']+'.npz')).is_file()
    def key(v):return (v['name'],float(v['sigma']))
    power={key(v):v for v in rows('power')}
    assert len(power)==len(rows('power'))==99
    groups=collections.defaultdict(list)
    for v in rows('tests'):groups[key(v)].append(v)
    assert set(groups)==set(power)
    for k,row in power.items():
        sample=groups[k]
        assert len(sample)==len({(r['task'],r['method']) for r in sample})==16
        for r in sample:
            near(r['L'],row['L']);near(r['U'],row['U'])
            assert 0<=float(r['null'])<=1. and 0<=float(r['offset100'])<=1.
        for part in ('train','test'):
            direct=[float(r['null']) for r in sample if r['method']=='direct' and r['group']==part]
            assert len(direct)==4
            near(max(direct),row[part])
        assert float(row['train'])<=.0100001
        plan=cfg[k[0]]
        sd=k[1]*float(plan['scale'])
        near(row['sd'],sd)
        probs=[]
        for j in cases:
            signal=float(plan['case'+j])
            p=sum(.5*math.erfc(z/(math.sqrt(2)*sd))for z in [signal-float(row['L']),float(row['U'])-signal])
            near(row['p'+j],p)
            probs.append(p)
        near(min(probs),row['least']);near(max(probs),row['best'])
    curve=[float(power['split',s]['least']) for s in [30,50,75,100,125,150,200,300,500]]
    assert all(a>=b for a,b in zip(curve,curve[1:]))
    orient=rows('orientation')
    assert len(orient)==len({(key(v),v['e']) for v in orient})==180
    for v in orient:
        assert v['name'] in labels and v['e'] in ('0.0','0.4','0.75','0.78','0.8')
        assert max(abs(float(v[k]))for k in ['quadrature','orientation'])<1.e-7
        assert 0<=float(v['phase_min'])<=float(v['isotropic'])+1.e-10<=float(v['phase_max'])+2.e-10<=1.000000001
        near(v['minimum_example'],power[key(v)]['least'])
    limits=rows('precision')
    biased=rows('bias')
    assert len(limits)==8 and len(biased)==len({(q['sigma'],q['bias']) for q in biased})==32
    assert all(float(p['sigma90'])>float(q['sigma90'])for p,q in zip(limits,limits[1:]))
    plan=cfg['split']
    for q in limits+biased:
        b=float(q['bias'])
        sd=float(plan['scale'])*float(q.get('sigma',q.get('sigma90')))
        L,U=float(q['L']),float(q['U'])
        def prob(x):
            return .5*(math.erfc((x-L)/(math.sqrt(2)*sd))+math.erfc((U-x)/(math.sqrt(2)*sd)))
        worst=min(prob(float(plan['case'+j])+sign*b) for j in cases for sign in (-1,1))
        if 'sigma90' in q:
            near(worst,.9);near(q['least'],.9)
            assert 0<=float(q['worst_test'])<=.01
        else:
            ref=power['split',float(q['sigma'])]
            near(worst,q['protected_least'])
            near(L,float(ref['L'])-b);near(U,float(ref['U'])+b)
            assert float(q['protected_test'])<=float(ref['test'])+1.e-12
            assert float(q['raw_least'])>=worst-1.e-12
    print('Checked 32 calibration scenarios and eight precision crossings')
    print('Resolved velocities verified',len(ranks),'date choices,',len(power),'power rows,',len(orient),'orientation averages')
def accounts():
    row,=read('operations/summary.csv')
    def count(k):return int(row[k])
    assert count('unresolved')==count('active')==0
    assert count('successful')+count('audited')==count('array_elements')
    assert count('cancelled')+count('failed')+count('out_of_memory')==count('audited')
    retries=read('operations/retry_checks.csv')
    assert len(retries)==count('audited') and all(r['settled']=='1' for r in retries)
    assert len(read('operations/ledger.csv'))==count('arrays_or_single_jobs')
    print('Operations',count('array_elements'),'accounted for')
def manifest():
    index=D.parent/'MANIFEST.sha256'
    if not index.exists():return
    files=set()
    for line in index.read_text().splitlines():
        sig,name=line.split('  ',1)
        f=(index.parent/name).resolve()
        assert index.parent in f.parents and f not in files and sha(f)==sig,name
        files.add(f)
    print('Bundle SHA-256 digests',len(files))
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--local',action='store_true',help='include raw sources retained only in the full workspace')
    q=ap.parse_args()
    primary();rawfiles(q.local);mathchecks();observing();campaign();velocities();accounts();linked();manifest()
    print('Verified')
if __name__=='__main__':main()
