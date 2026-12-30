"""Verify shared source records against a pinned local Git object, read only."""
import hashlib,csv,subprocess
from pathlib import Path
D=Path(__file__).resolve().parents[1]
PIN='770f1ab16a9a784b001313a66a3a7505d5ae119f'
def retrieve(name):
    return subprocess.check_output(['git','-C',str(D.parents[1]),'show',PIN+':'+name])
def main():
    rows=[]
    for r in csv.DictReader((D/'indi/inputs.csv').open()):
        source=r['source']
        if not source.startswith('brown-dwarfs/companion-data/'):continue
        b=retrieve(source)
        assert len(b)==int(r['bytes']) and hashlib.sha256(b).hexdigest()==r['sha256'],source
        rows.append(dict(**r,commit=PIN))
    assert len(rows)==8
    with (D/'provenance/epsilon_overlap.csv').open('w',newline='')as h:
        w=csv.DictWriter(h,list(rows[0]))
        w.writeheader();w.writerows(rows)
    for name in ('epsilon_indi_tests','blind_trials'):
        b=retrieve('brown-dwarfs/epsilon-indi-checks/'+name+'.csv')
        (D/f'provenance/reference_{name}.csv').write_bytes(b)
    print('Same eight inputs across local and pinned reductions',PIN)
if __name__=='__main__':main()
