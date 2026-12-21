from components import *
z=set(ids())
for k in 'gr':
 old=set(int(v) for f in glob.glob('ext/'+k+'*.list') for v in open(f));print(k,len(z),len(z-old),len(old),len(read(k)))
r=read('r');old=set(int(v) for f in glob.glob('ext/c*.list') for v in open(f))
print('c',len((set(r.source_id)|set(r.source_id_secondary))-old))
