"""Get the Java 2014 Hipparcos-2 reference solutions for frame calibration."""
from pathlib import Path
import zipfile,re,io,csv,hashlib,os,time
from raw import hkeys
def run():
 z=zipfile.ZipFile('ResRec_JavaTool_2014.zip')
 files={int(Path(i).stem[1:]):i for i in z.namelist() if re.search(r'(?:^|/)H\d{6}\.d$',i)}
 assert len(files)==117950
 keys=['hip','isol_n','f2','ra','dec','plx','pmra','pmdec','e_ra','e_dec','e_plx','e_pmra','e_pmdec','hp','bv','nc']
 labels=['hip','sn','f2','ra','dec','plx','pm_ra','pm_de','e_ra_rad','e_de_rad','e_plx','e_pm_ra','e_pm_de','hp_mag','b_v','nc']
 with open('hip2java.tmp','w') as f:
  w=csv.writer(f);w.writerow(labels)
  for i,(h,key) in enumerate(files.items()):
   lines=z.read(key).splitlines()
   values=[u.decode() if b'---' not in u else '' for j in (6,8,10) for u in lines[j][1:].split()]
   assert len(values)==len(hkeys), (h,lines[:12])
   d=dict(zip(hkeys,values))
   assert int(d['hip'])==h
   w.writerow([d[k] for k in keys])
   if i%20000==0:print(i,time.ctime(),flush=True)
 os.replace('hip2java.tmp','hip2java.csv')
if __name__=='__main__':run()
