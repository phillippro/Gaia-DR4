"""Full 24-night posterior quantiles from the two reserved-publication-visit likelihood.
Do not combine two velocity estimates of a shared exposure. Verify the group
evidence against the previously stored contrast calculation for every row.
"""
from union_future import *
from noise_post import names,params,summarize,write
def updated(v,k,n=4):
    new,_,y,var=testdata(v)
    Z=[];keep=[]
    for r in range(n):
        a=[]
        for j in range(4):
            file,w,ln,ll=entries(v,r,j,k,new,y,var)
            a.append(ln)
            if j<2:continue
            with np.load(F/(file+'.npz')) as f:
                labels=list(f['fields'])
                col=f['y'][:,[labels.index(key) for key in params]]
            assert np.isfinite(col).all() and abs(w.sum()-1.)<1.e-8
            keep.append((k,r,j,col,w))
        Z.append(a)
    return np.array(Z),keep
def run(v):
    cache={k:updated(v,k) for k in names}
    out=[];hist=[];name=v.replace('seg','union')
    summarize(name,names,cache,4,out,hist)
    for k in names:summarize(name,[k],cache,4,out,hist)
    write('combined_parameters_'+name,out)
    write('combined_period_'+name,hist)
if __name__=='__main__':run(sys.argv[1])

