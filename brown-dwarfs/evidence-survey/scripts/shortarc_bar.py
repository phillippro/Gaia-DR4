"""Integrate excess motion for the two-image systems by posterior overlap."""
from ratio import *
ids=['176535','112863','206505']
j=int(sys.argv[1]);k=ids[j]
rows=[]
for i in range(3):rows.extend(run(k,'shortarc',i,8192,6))
write('shortarc_overlap_'+k,rows)
