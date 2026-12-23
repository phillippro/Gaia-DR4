"""Optional full refresh, without overwriting the saved DR4 light curves."""
from pathlib import Path
from download_aip import run
from import_phot import ingest
ids=Path('aip_ids.txt').read_text().split()
run(ids,'fresh')
x=ingest(Path('fresh_result.dat').read_bytes())
assert not x.duplicated(['source_id','transit_id']).any()
print('Downloaded',len(x),'FoVs.',len(set(ids)-set(x.source_id)),'IDs missing.')
x['provider']='AIP'
x.to_csv('fresh_visits.csv.gz',index=False)
