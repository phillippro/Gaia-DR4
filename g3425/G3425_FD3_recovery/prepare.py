import os,sys
from pathlib import Path
import numpy as np,pandas as pd
here=Path.cwd(); src=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/g34spec/release').resolve()
os.chdir(src);sys.argv=[sys.argv[0],str(src/'sed')]
s=Path('phase.py').read_text().split("ctx={'__name__'")[0];env={};exec(s,env);s=env['s']
s=s.replace("Y.append(np.interp(sam,hr,spect))","Y.append(np.interp(grid+zero,hr,spect)+1.)")
s=s.replace("sam=grid+measured;","zero=offset[(str(p.stem),arm)]-v1;sam=grid+zero;")
s=s[:s.index(' Y=np.array(Y);W=')]+" return wave,np.array(Y),np.array(W),np.array(meta),templates,hr\n"
ctx={'__name__':'prep'};exec(s,ctx)
x=pd.read_csv('nights.csv',dtype={'obsid':str});ctx['offset']=dict(zip(zip(x.obsid,x.arm),x.primary_RV))
from astropy.time import Time
out=here/'input';out.mkdir(exist_ok=True)
for arm in 'BR':
 for speed in [0,10,50,100,150,200]:
  w,y,wt,m,temps,hr=ctx['make'](arm,inject=speed or None)
  t=np.array([Time(v.replace(':0.000',':00.000')).jd-2457400 for v in m[:,2]])
  np.savez(out/f'{arm}{speed}.npz',wave=w,y=y,weights=wt,t=t,snr=m[:,3].astype(float),names=m[:,0])
