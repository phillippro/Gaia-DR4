from pathlib import Path
import pandas as pd,subprocess,sys,shutil
d=Path("dense");d.mkdir(exist_ok=True)
for name in ['joint.py','al.npz','rv.csv','bank.py','evidence.py','design27.py','forecast.py','inspect_rates.py']:
 shutil.copy(name,d/name)
for name,old,new in [('design27.py','range(120)','range(210)'),('forecast.py','baseline(66)','baseline(210)')]:
 f=d/name;f.write_text(f.read_text().replace(old,new))
x=pd.read_csv("allslots.csv")
pd.concat([g.iloc[sorted(set([0,len(g)//2,len(g)-1]))] for _,g in x.groupby('night')]).to_csv(d/'slots.csv',index=False)
def run(*args):subprocess.run([sys.executable,*args],cwd=d,check=True)
run("design27.py")
run("-c", """
from bank import *
a=np.vstack([np.load(file)['q'] for file in sorted(Path('..').glob('bank[0-9]*npz'))])
q=np.vstack([a[a[:,0]==i][:768] for i in range(3)])
with mp.get_context('fork').Pool(6) as pool:v=np.array(pool.map(one,q,chunksize=8))
np.savez_compressed('bank999.npz',q=q,v=v)
""")
run('forecast.py')
run('inspect_rates.py')
