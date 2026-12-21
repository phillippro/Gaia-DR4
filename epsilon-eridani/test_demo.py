from pathlib import Path
import subprocess,sys,tempfile
import pandas as pd
import numpy as np
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)
    for cmd in (['--demo'],['--input',str(p/'a/synthetic.csv')]):
        out=p/('a' if cmd[0]=='--demo' else 'b')
        subprocess.run([sys.executable,'analysis.py',*cmd,'--out',str(out)],check=True,stdout=subprocess.DEVNULL)
    for f in (p/'a').glob('*.csv'):
        if f.name!='synthetic.csv':
            pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(p/'b'/f.name),rtol=1e-6,atol=1e-7)
    d=pd.read_csv(p/'a/results.csv')
    assert np.isfinite(d.values).all()
    assert abs(d.iloc[:172].iloc[86:].sort_values('chi2').iloc[0].e-.24)<.08
    print("PASS")
