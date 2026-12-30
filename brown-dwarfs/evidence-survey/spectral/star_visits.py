"""Reacquire the resolved primary's Gaia RVS data from the neighboring inventory."""
from pathlib import Path
import csv,hashlib
from astropy.time import Time
D=Path(__file__).resolve().parent
def build():
    f=D.parents[1]/'companion-data/results/gaia_transits.csv'
    with f.open() as h:r=list(csv.DictReader(h))
    rows=[v for v in r if v['source_id']=='2885863400349980288' and v['status']=='transit RV'
          and v['rv_validity_flag']=='true' and v['rv_outlier']=='no' and v['rv_assumed_sb2']=='false']
    assert len(set(v['transit_id'] for v in rows))==len(rows)==26
    rows.sort(key=lambda v:float(v['bjd_tcb']))
    for a in rows:
        assert a['name']=='CD-35 2722 A' and float(a['sigma_kms'])>0.
        a.update(bjd_tdb=Time(float(a['bjd_tcb']),format='jd',scale='tcb').tdb.jd,
                 table_hash=hashlib.sha256(f.read_bytes()).hexdigest())
    with (D/'gaia_rvs_A.csv').open('w') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':build()

