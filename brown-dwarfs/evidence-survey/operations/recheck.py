"""Rebuild the standard and full image-covariance likelihoods in a temporary directory. Rerun every sealed
test orbit, including the nine beyond the first six. No existing binary or
production fit is changed. The isolated check uses the local C++ compiler.
"""
from pathlib import Path
import csv,os,sys,shutil,tempfile,subprocess
D=Path(__file__).resolve().parents[1]
def main(out):
    with tempfile.TemporaryDirectory(prefix='orbit-check-') as d:
        p=Path(d)
        env={k:v for k,v in os.environ.items() if not k.startswith('BD_')}
        env.update({k:'1' for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','PYTHONDONTWRITEBYTECODE')})
        for name in ['lib','scripts','inputs','operations','validation']:(p/name).mkdir()
        files=['lib/orbit.cpp','scripts/joint.py','scripts/check_model.py','operations/build.sh']
        files+=[str(path.relative_to(D)) for path in (D/'lib').glob('*.h')]
        cases=sorted(f.name[:-8] for f in (D/'validation').glob('*_old.npz'))
        assert len(cases)==15
        for k in cases:files+=['inputs/'+k+'.npz','validation/'+k+'_old.npz']
        for f in files:shutil.copyfile(D/f,p/f)
        subprocess.run(['bash','operations/build.sh'],check=True,cwd=p,env=env)
        build=(p/'operations/build.sh').read_text().replace('-std=c++17','-DBD_MORE -std=c++17').replace('lib/orbit.so','lib/extended.so')
        assert '-DBD_MORE' in build and 'extended.so' in build
        subprocess.run(['bash','-c',build],check=True,cwd=p,env=env)
        test="""import csv,os
from check_model import validate,REFS
import traceback
out=[]
extended=os.environ.get('BD_LINKS')=='more'
for k in sorted(REFS):
    if not extended and k in ('4113','42581'):continue
    try:
        r=validate(k)
        print(k,r['max_pred_delta'],r['dense_logL_diff'],flush=True)
        out.append(r)
    except Exception:
        print('failed',k,flush=True)
        traceback.print_exc()
assert len(out)==(15 if extended else 13)
with open('validation/new.csv','w',newline='') as f:
    w=csv.DictWriter(f,list(out[0]));w.writeheader();w.writerows(out)
"""
        (p/'scripts/check_all.py').write_text(test)
        subprocess.run([sys.executable,'-u','scripts/check_all.py'],check=True,cwd=p,env=env)
        with open(p/'validation/new.csv') as f:base={r['hd']:r for r in csv.DictReader(f)}
        env['BD_LINKS']='more'
        subprocess.run([sys.executable,'-u','scripts/check_all.py'],check=True,cwd=p,env=env)
        with open(p/'validation/new.csv') as f:
            for r in csv.DictReader(f):
                if r['hd'] in base:
                    for k in set(r)-{'hd','us_per_AB'}:
                        assert abs(float(r[k])-float(base[r['hd']][k]))<1e-7
        shutil.copyfile(p/'validation/new.csv',out)
if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)>1 else D/'validation'/'recheck.csv')
