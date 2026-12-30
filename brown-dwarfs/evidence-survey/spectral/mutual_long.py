"""Two-sided IAS15 stress test of four selected local fits, at two tolerances."""
from mutual_local import selection,decode,checkspan,names,write_rows
import time,sys
def one(i,years):
    j,k=divmod(i,len(names)-1)
    key=names[k+1];eps=[1.e-9,1.e-11][j]
    v,q,c=selection(key);x=decode(v)
    rows=[]
    for dt in (years,-years):
        start=time.time()
        a=checkspan(x,q,dt,epsilon=eps)
        record=dict(key=key,chi=c,dt=dt,eps=eps,elapsed=time.time()-start,**a)
        print(record,flush=True)
        rows.append(record)
    write_rows('long_%s_%d_%d'%(key,years,j),rows)
if __name__=='__main__':
    one(int(sys.argv[1]),int(sys.argv[2]))

