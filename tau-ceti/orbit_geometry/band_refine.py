"""Tighten the two smallest wide-band joint lower bounds."""
from band_check import *
def refine():
    lock()
    out=[]
    g,_=get();h=records()
    L,r,_=weighted(h,'group')
    c=read('band_cells_7')
    for k,a,targets in [('weighted_visits',590.,['weighted_visits']),('both_external',350.,list(TAGS))]:
        part=c[(c.tag==k)&(c.alpha==a)]
        assert len(part)==40
        for row in part.itertuples():
            low,high=row.low,row.high
            if low<.003:
                m=4096;step=.01
                lows=[];highs=[]
                for t in range(2*row.start,2*row.end):
                    p=np.arange(50*t,50*t+51)/100.
                    gh=Geometry(h,'base',p,custom=L)
                    gg=Geometry(g,'base',p)
                    arrays=[loss_mesh(gh,r,row.sense,a,7.,m)]
                    for tag in targets:arrays.append(loss_mesh(gg,g[tag+'_held'].values,row.sense,a,7.,m))
                    lows.append(np.maximum.reduce([q[0] for q in arrays]).min())
                    highs.append(np.maximum.reduce([q[1] for q in arrays]).min())
                    del arrays
                low=max(low,min(lows));high=min(high,min(highs))
                print(k,row.start,low,high,flush=True)
            else:m,step=1024,.05
            assert low<=high+1.e-8
            out.append(dict(tag=k,alpha=a,sign=row.sense,start=row.start,end=row.end,
                 angles=m,step=step,original_low=row.low,original_high=row.high,low=low,high=high))
    save('band_refined',out)
    print(pd.DataFrame(out).groupby(['tag','alpha'])[['low','high']].min())
if __name__=='__main__':refine()
