"""Extract CLS orbital templates and RV noise scales from the archived CLS-I file."""
from pathlib import Path
import sys,hashlib
from urllib.request import urlopen
import pandas as pd
url='https://raw.githubusercontent.com/leerosenthalj/CLSI/689d49178f8cab5a0c8d5291035786423c530953/legacy_tables/system_props.csv'
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path('system_props.csv')
if not path.exists(): path.write_bytes(urlopen(url,timeout=90).read())
assert hashlib.sha256(path.read_bytes()).hexdigest()=='4f88872f9c2cec049c9e8b8df9b5dfda19883b88a808f7256dc6f3859f82f835'
d=pd.read_csv(path,dtype={'name':str},low_memory=False)
keys=['name','num_planets','jit_k','jit_j','jit_lick','jit_apf']+[f'{x}{j}' for j in range(1,9) for x in ['per','tp','w','e','k','status']]
d[keys].to_csv('data/cls.csv',index=False)
