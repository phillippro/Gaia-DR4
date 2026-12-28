"""Re-reduce the archived bytes, audit the final totals, and test the model on artificial signals."""
import hashlib, tempfile, pathlib, sys, scipy, matplotlib, reduce
from census import *
from orbits import physical,solve

def digest(path):
    h=hashlib.sha256()
    with gzip.open(path,'rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def test_reduce():
    print('Python',sys.version,'SciPy',scipy.__version__,'NumPy',np.__version__,'Matplotlib',matplotlib.__version__)
    assert digest('raw/epoch.vot.gz')==Path('epoch_unpacked.sha256').read_text().split()[0]
    with tempfile.TemporaryDirectory(dir='.') as folder:
        reduce.R=Path(folder)
        reduce.do()
        assert digest(reduce.R/'transits.csv.gz')==digest(R/'transits.csv.gz')
        assert (reduce.R/'coverage.csv').read_bytes()==(R/'coverage.csv').read_bytes()
        reduce.R=R
    print('SHA and independent repeat of reduction passed')
def test_analysis():
    a=csvread(R/'gaia_hosts.csv');data=epochs();sel=csvread(R/'selection.csv');st=samples()
    assert len(a)==len(st)==len(sel)==len(data)==303
    for j,(r,s,w) in enumerate(zip(a,sel,st)):
        assert r['source_id']==w['source_id']==s['source_id']
        obj=system(w,data[r['source_id']])
        z=obj['z'];v,k,_=power(obj,z)
        assert abs(float(r['score'])-v[0])<1.e-7
        assert (v[0]>float(r['critical_score']))==(r['flag']=='1')
        assert r['nonannual']==s['outcome']
        assert (r['flag']=='1' and not .85<=float(r['period_yr'])<=1.15)==bool(int(s['outcome']))
        assert s['host']!='TOI-4504' or not s['lambda_deg'] and s['use']=='0'
        # Exact grid-frequency, noiseless motion with nonzero parallax and nuisance space.
        y=obj['A'][12]@np.array([.2,.1,-.08,.14])+obj['q']@np.arange(7)
        v,k,_=power(obj,y)
        assert (abs(v[0]-1)<1.e-7 and k[0]==12)
    print('All 303 observed scores, IDs, selections and 303 synthetic sinusoidal orbit tests passed')
    m=np.array([.1,1.,5.,13.,50.,300.,3000.])*JUP;P=2.37
    q=st[2];alpha=1000/q['dist_pc']*m*(P/(q['star_msun']+m))**(2/3.)
    b=alpha[:,None]*np.array([1.,0.,0.,.5])
    al,i,mm=physical(b,P,q)
    assert np.allclose(mm,m/JUP) and np.allclose(i,60)
    assert len(csvread(R/'sensitivity.csv'))==303*24
    assert len(csvread(R/'kepler_profiles.csv'))==sum(int(r['flag']) for r in a)==24
    primary=csvread(R/'association.csv')[0]
    for big,key in ((True,'larger_angle'),(False,'smaller_angle')):
        sub=[s for s in sel if int(s['use']) and (abs(float(s['lambda_deg']))>30)==big]
        assert len(sub)==int(primary[key+'_N']) and sum(int(s['outcome']) for s in sub)==int(primary[key+'_flags'])
    import json
    stats=json.loads((R/'summary.json').read_text())
    assert len(csvread(R/'nonannual_injections.csv'))==7272
    assert sum(int(r['n']) for r in csvread(R/'nonannual_injections.csv'))==stats['all']['valid_injections']==923280
    assert len(csvread(R/'high_sensitivity.csv'))==145
    t=csvread(R/'targets.csv')
    assert len(t)==24 and sum(int(r['nonannual']) for r in t)==20
    assert sum(int(r['primary'])*int(r['nonannual']) for r in t)==16
    assert len(csvread(R/'window_check.csv'))==15
    assert all(float(r['lo95'])<1<float(r['hi95']) for r in csvread(R/'association.csv'))
    print('Verified injection, sensitivity subset, model intervals, stability and target counts')
    print('Mass inversion 0.1 to 3000 Jupiter masses, inclination, and sample totals passed')
def test_visits():
    import json
    ref=json.loads(Path('../mutual_inclinations/provenance.json').read_text())['transit_data']
    visits=R/'transits.csv.gz'
    assert digest(visits)==ref['sha256_uncompressed']
    with gzip.open(visits,'rt') as f:
        assert sum(1 for row in csv.DictReader(f))==24133
    print('Verified SHA-256 and 24,133 reduced Gaia visits')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Please enable Python assertions')
    test_visits()
    if '--raw' in sys.argv:
        test_reduce()
    test_analysis()
