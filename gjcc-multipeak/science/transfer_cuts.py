"""Test transfer of frozen thresholds and check scores on all backgrounds."""
from evaluate import R,D,pd,np,base,FROZEN
def main():
    a=pd.read_parquet(D/'legacy_pairs.parquet')
    t=pd.read_parquet(D/'field_pairs.parquet')
    t=t[t.kind!=2]
    grid=[];quant=[]
    cuts={'frozen':FROZEN,'legacy':base(a)['cut'],'field':base(t)['cut']}
    for name,test in [('legacy',a),('field',t)]:
        for group,h in [('all',test)]+list(test.groupby('noise')):
            for label,c in cuts.items():
                z=base(h,c,label,group)
                grid.append(dict(dataset=name,**z))
            for y,h1 in h.groupby('positive'):
                levels=[.5,.9,.99,.999,.9995,1.]
                quant.append(dict(dataset=name,group=group,positive=y,n=len(h1),
                    **{f'q_{q}':s for q,s in zip(levels,np.quantile(h1.ml,levels))}))
    pd.DataFrame(grid).to_csv(D/'threshold_transfer.csv',index=False)
    pd.DataFrame(quant).to_csv(D/'distribution.csv',index=False)
    print(pd.DataFrame(grid).query('group=="all"')[['dataset','protocol','ml_fp','ml_tp','ml_correct']].to_string(index=False))
if __name__=='__main__':main()
