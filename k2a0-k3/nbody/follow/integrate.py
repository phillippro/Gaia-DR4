import subprocess,sys,pandas as pd,numpy as np,concurrent.futures as cf
from pathlib import Path
def work(p):
 f,h,yrs=p
 r=subprocess.run(['./long',str(h),str(yrs)],input=f.read_bytes(),capture_output=True,check=True)
 z=f.stem+' '+str(h)+' '+r.stdout.decode().strip()
 print(z,flush=True)
 Path('logs/'+f.stem+'_'+str(h)+'_'+str(yrs)).write_text(z)
if __name__=='__main__':
 Path('logs').mkdir(exist_ok=True)
 tasks=[(f,float(sys.argv[1]),int(sys.argv[2])) for f in sorted(Path('init').glob('*.txt'))]
 with cf.ThreadPoolExecutor(int(sys.argv[3])) as pool:list(pool.map(work,tasks))
