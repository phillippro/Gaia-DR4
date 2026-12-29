import pandas as pd,hashlib
from pathlib import Path
f=Path('controls.parquet')
if not f.exists():f.write_bytes(b''.join(p.read_bytes() for p in sorted(Path('inputs').glob('part*'))))
assert hashlib.sha256(f.read_bytes()).hexdigest()==Path('controls.sha256').read_text().split()[0]
Path('raw').mkdir(exist_ok=True)
for sid,d in pd.read_parquet(f).groupby('source_id'):
 d.to_parquet('raw/%d.parquet'%sid,index=False)
