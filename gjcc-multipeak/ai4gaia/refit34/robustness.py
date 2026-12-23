"""Delete complete runs of RV visits. Use a fixed-size, reproducible posterior subsample."""
from joint import *
def trial(args):
    sid,rv,runs=args
    sub=ingest(rv[rv.source_id==sid]).sort_values('tcb_jd')
    if sub.empty:return []
    draws=np.vstack([np.load('cache/%s_%d.npz'%(sid,j))['draw'][:1024] for j in runs])
    rows=[]
    def record(sub,variant,tag='all',n=0):
        l,dark,line,_,_=rvfit(sub,draws,grids=36)
        rows.append(dict(idx=list(DATA).index(sid)+1,source_id=sid,test=variant,deleted=tag,removed=n,lnB_rv=le(l),lnB_line=line,lnB_dark=le(dark),P50=q(draws[:,0],wnorm(l))[1]))
    record(sub,'subsample')
    for dur in [4,365.25]:
        t=sub.tcb_jd.to_numpy()
        g=np.cumsum(np.r_[0,np.diff(t)>4]) if dur==4 else np.floor((t-2455197.5)/dur)
        for i in np.unique(g):
            mask=g==i
            record(sub.loc[~mask],'gap4d' if dur==4 else 'year',round(np.min(t[mask]),2),int(mask.sum()))
    if sub.instrument.nunique()>1:
        for inst in sub.instrument.unique():record(sub.loc[sub.instrument!=inst],'instrument',inst,int((sub.instrument==inst).sum()))
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--jobs',type=int,default=2);p.add_argument('--pilot',action='store_true')
    args=p.parse_args()
    rv=pd.read_csv('rv_epochs.csv',dtype={'source_id':str})
    todo=[(sid,rv,[0] if args.pilot else [0,1]) for sid in DATA]
    with ProcessPoolExecutor(args.jobs) as pool:df=pd.DataFrame(sum(pool.map(trial,todo),[]))
    df.to_csv('rv_delete.csv',index=False,float_format='%.8g')
    print(df.groupby(['idx','test']).lnB_rv.min().unstack().round(2))
