import glob,os,csv
for folder in ['main']+sorted(glob.glob('ref*/')):
 done={int(row['j']):row['status'] for row in csv.DictReader(open(folder+'/tidal.csv'))}
 from collections import Counter
 print(folder,len(done),Counter(done.values()))
 for f in sorted(glob.glob(folder+'/i*.csv')):
  j=int(os.path.basename(f)[1:-4])
  if j in done: continue
  try:
   row=open(f).readlines()[-1].strip().split(',')
   print('%3d %7.0f  %.5f  %.4f  %.5f'%(j,*map(float,row[:4])))
  except:pass
