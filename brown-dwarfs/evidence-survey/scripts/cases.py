"""Targeted robustness runs. Evidence for different datasets is never directly divided."""
from sample import *
def catalog():
    cases=[]
    def add(k,folder,preset='base',models=(0,1,2),drop=None,outlier=None):
        for model in models:cases.append((k,folder,preset,model,drop,outlier))
    add('206893','fixed','fixed277',(1,2,3,4))
    for mjd in (59802.384,60146.341):
        add('4747','drop'+str(int(mjd)),drop=mjd)
    for k in ('4747','206893','984','72946','190406'):
        add(k,'coldG','coldG',(0,1,2,3) if k=='206893' else (0,1,2))
    for mjd in (59802.384,60146.341):
        add('4747','inflate'+str(int(mjd)),'coldG',(0,1,2),outlier=mjd)
    for k in ('4747','206893','72946'):
        add(k,'binary','binary',(2,3))
    return cases
def case_data(k,folder,outlier):
    d=config(k)
    if outlier:
        i=np.flatnonzero(d['ti']==outlier)
        assert len(i)==1 and d['cams'][i[0]]=='GRAVITY'
        sl=slice(2*i[0],2*i[0]+2)
        d['ci'][sl,sl]+=np.eye(2)*2.**2
    return d
if __name__=='__main__':
    import sys
    i=int(sys.argv[1]);rep=int(sys.argv[2]) if len(sys.argv)>2 else 0
    k,folder,preset,model,drop,outlier=catalog()[i]
    data=case_data(k,folder,outlier)
    print(i,k,folder,model,outlier,flush=True)
    run(k,model,131700+i+1000*rep,560 if rep==0 else 670,'rwalk' if rep==0 else 'rslice',1. if rep==0 else .93,
        preset,drop,folder,.065,70,data)

