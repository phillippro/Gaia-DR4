import glob,os
for k in ['a','m','h','j','h1','j1']:
 f=[p for p in glob.glob(k+'/*') if '.' not in p]
 print(k,len(f),sum(1 for p in f if os.path.getsize(p)<100),sum(open(p,'rb').read().count(b'\n')-1 for p in f))
