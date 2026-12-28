"""Independent data, posterior draw and output consistency checks."""
from common import *
from pathlib import Path
import sys,hashlib,gzip,json,re,math,ast
from scipy.stats import spearmanr
def check_inputs():
    inputs=Path('inputs.sha256').read_text().splitlines()
    for line in inputs:
        sha,f=line.split('  ',1)
        assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==sha,f
    meta=json.loads(Path('provenance.json').read_text())['transit_data']
    assert hashlib.sha256(gzip.open(meta['file']).read()).hexdigest()==meta['sha256_uncompressed']
    assert len(read(RAW/'transit.csv'))==374
    print('Verified',len(inputs),'frozen files and the decompressed epoch table',flush=True)
def observations():
    a=by(E/'selection.csv')
    assert len(a)==303 and sum(int(t['use']) for t in a.values())==262
    j=by(R/'joint_pairs.csv');ga=by(R/'gaia_only_profiles.csv')
    p={h:v for h,v in j.items() if int(v['planetary'])}
    g={h:v for h,v in ga.items() if int(v['was_primary'])}
    for name,items in [(j,12),(ga,19),(p,9),(g,16)]:
        assert len(name)==len({r['source_id'] for r in name.values()})==items
        for h,t in name.items():
            assert t['source_id'].isdecimal() and t['source_id']==a[h]['source_id'] and t['inner']==a[h]['planet']
            assert 0<=float(t['tilt_min'])<=90 and abs(float(t['lambda_deg']))==float(t['abs_lambda'])
    assert set(j)&set(g)=={'HAT-P-11','K2-232','WASP-8'}
    assert sum(int(r['reach_25yr']) for r in g.values())==14 and sum(int(r['beyond_acc']) for r in g.values())==4
    assert len(by(R/'gaia_asoi.csv'))==2 and len(by(R/'archive_check.csv'))==18
    assert len(by(R/'astro_psi_pairs.csv'))==6
    master=by(R/'host_crossmatch.csv')
    assert master.keys()==a.keys()
    assert {h for h in master if int(master[h]['b2_primary9'])}==set(p)
    assert {h for h in master if int(master[h]['epoch_fit16'])}==set(g)
    assert all(master[h]['gaia_dr4_source_id']==a[h]['source_id'] for h in master)
    assert master['TOI-4504']['lambda_deg']==''
    counts=read(R/'counts.csv')
    assert [(int(z['total']),int(z['motion'])) for z in counts]==[(74,5),(188,11)]
    for h,v in by(R/'astro_orbits.csv').items():
        assert abs(float(v['tilt50'])-float(master[h]['epoch_median_min_deg']))<1.e-9
        assert abs(float(v['frac_mass_below13'])-float(master[h]['epoch_frac_m_below13']))<1.e-10
    assert sum(int(t['b2_and_motion']) for t in counts)==3
    cal=by(R/'spin_training.csv')
    assert len(cal)==233 and not set(cal)&(set(j)|set(ga))
    assert {r['host'] for r in read(R/'missing_angles.csv')}==set(by(C/'published_joint_fits.csv'))-set(j)
    for t in j.values():
        i=float(t['in_i']);o=float(t['out_i'])
        assert abs(float(t['tilt_from_point_i'])-min(abs(i-o),abs(180-i-o)))<1.e-9
    print('All star, planet and source matches checked. Sample sizes 303, 262, 12, 9, 16 and 233',flush=True)
    return j,p,g
def controls(j,p,g):
    ranks=by(R/'rank_tests.csv','case')
    for tag,rows in [('planets',p),('all_mass',j)]:
        vals=list(rows.values())
        rho=spearmanr(col(vals,'abs_lambda'),col(vals,'tilt_min'))[0]
        assert abs(rho-float(ranks[tag]['rho']))<1.e-10
    ea=by(R/'extension_exact.csv','case')['B2_and_three_points']
    z=read(R/'extended_pairs.csv')
    assert len(z)==15 and abs(float(ea['rho'])-spearmanr(col(z,'abs_lambda'),col(z,'tilt_min'))[0])<1.e-10
    assert int(ea['permutations'])==math.factorial(15)
    k=read(R/'extension_orders.csv');assert len(k)==238
    d=read(R/'orientation_trials.csv')
    assert len(d)==16*21 and sum(int(t['n'])for t in d)==1376256
    assert all(0<=float(t['efficiency'])<=1. for t in d)
    h=read(R/'observed_null_histograms.csv')
    assert sum(int(t['count']) for t in h if t['scale']=='posterior')==20000
    assert len(read(R/'followup_scenarios.csv'))==29
    chk=json.loads((R/'population_validation.json').read_text())
    assert abs(chk['delta_prob'])<.001 and abs(chk['delta_bf'])<.001
    for fname in ['population','astro_population','spin_joint','spin_gaia']:
        for r in read(R/(fname+'.csv')):
            assert 0<float(r['Pr_broader'])<1 and 0<float(r['BF_slope_over_null'])<1000
            if 'population_rho50' in r:
                assert -1<=float(r['population_rho025'])<=float(r['population_rho50'])<=float(r['population_rho975'])<=1
    q=by(R/'spin_joint.csv','variant')
    assert abs(float(q['working']['population_rho50'])-float(q['finer_numerics']['population_rho50']))<.001
    html=Path('orbital-tilts.html').read_text()
    records=ast.literal_eval(re.search(r'const rows=(\[.*?\]);',html,re.S)[1])
    assert len(records)==9
    for h,x,i,o,y,lo,hi in records:
        t=p['HD 39091' if h=='π Men' else h]
        assert abs(float(t['out_i'])-o)<1.e-7 and abs(fold(float(t['in_i']))-fold(i))<1.e-7
        assert np.allclose(np.array([x,y,lo,hi]),[float(t[r])for r in ['abs_lambda','tilt_min','tilt_lo','tilt_hi']])
    print('Verified correlations, posterior summaries, simulations, geometry examples and controls',flush=True)
def orbits(g):
    ids=set();reps=0
    for tag,model,n in [('quick','fit',1024),('intermediate','deep',2048),('astro','refined',4096)]:
        dst=by(R/(tag+'_orbits.csv'));assert dst.keys()==g.keys()
        for host,r in dst.items():
            z=[]
            for run in [0,1]:
                path=R/'draws'/(host.replace(' ','_')+'_'+model+'_'+str(run)+'.npz')
                with np.load(path) as f:
                    seed=int(f['seed']);assert seed not in ids;ids.add(seed)
                    assert str(f['source_id'])==g[host]['source_id'] and f['chain'].shape==(n,7)
                    x=f['chain'];assert np.all(np.isfinite(x)) and np.all(np.isfinite(f['loglike']))
                    assert np.all((x[:,1]>=0)&(x[:,1]<=.85)) and np.max(abs(x[:,2]))<=1
                    assert np.max(x[:,0])<=40.00001 and np.min(x[:,0])>=.59999999
                    assert np.min(x[:,3])>.0999999 and np.max(x[:,3])<80.0001
                    assert f['history'][-1,0]==1 and f['history'][-1,2]>0
                    z.append(x);reps+=1
            x=np.vstack(z)
            assert abs(float(r['frac_mass_below13'])-np.mean(x[:,3]<13))<1.e-9
            assert abs(float(r['i_fold50'])-np.median(np.degrees(np.arccos(abs(x[:,2])))))<1.e-6
            assert float(r['tilt16'])<=float(r['tilt50'])<=float(r['tilt84'])
        s=by(R/(tag+'_draw_correlations.csv'),'variant')['reference']
        print(tag,'rank over draws',*(round(float(s[k]),4) for k in ['q025','q50','q975']),flush=True)
    assert len(ids)==reps==96
    assert sum(float(t['frac_period_within10'])>=.7 for t in dst.values())==1
    print('Verified all 96 particle populations at three resolutions',flush=True)
def filecheck():
    for filename in ['correlation.png','gaia_only.png','inference.png']:
        with open(R/filename,'rb') as f:
            assert f.read(8)==bytes.fromhex('89504E470D0A1A0A')
            assert (R/filename).stat().st_size>50000
    for f in [Path('README.md'),Path('METHODS.md'),Path('RESULTS.md')]:
        for link in re.findall(r'\]\(([^)]+)\)',f.read_text()):
            if not link.startswith('https:'):assert Path(link.split('#')[0]).exists(),link
    for f in R.glob('*.csv'):
        with f.open(newline='')as stream:rows=list(csv.reader(stream))
        assert len(rows)>1 and all(len(r)==len(rows[0]) for r in rows),f
    print('Checked report links, three PNG figures and',len(list(R.glob('*.csv'))),'CSV tables')
if __name__=='__main__':
    check_inputs()
    if '--inputs' in sys.argv:sys.exit(0)
    j,p,g=observations();controls(j,p,g);orbits(g);filecheck()
    print('All checks passed')
