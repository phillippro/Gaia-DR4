"""Full FGK color cut, plus replication on the matched empirical ROC."""
from power import *
def main():
    ss,ids=strata()
    fg=pd.read_csv("four/fgk_bins.csv")
    meta=pd.DataFrame([s[:5] for s in ss],columns=['max_pc','min_bv','N','N_tight','CLS'])
    # No separate CLS response for the bluest F stars. Assign to adjacent cell.
    extra=fg[fg.lo_bv==.30]
    broad=meta.N.to_numpy().copy()
    for i,(a,b) in enumerate(zip([0,15,30,50,75],[15,30,50,75,100])):
        broad[i*3]+=extra[(extra.lo_pc>=a)&(extra.hi_pc<=b)].n.sum()
    assert sum(broad)==15249
    rows=[]
    g=read('response.csv.gz')
    k=0
    for tag,d in [('frozen',g[g['case']=='main']),('matched',g[g['case']=='exact'])]:
        sx=read('small_response.csv.gz' if tag=='frozen' else 'small_equal_response.csv.gz')
        for band,z,q,alts in [('giants',d,.1,[.05,.2,.3,.5]),('compact',sx[sx['case']=='compact'],.25,[.125,.5,.75])]:
            for arm in ['HG','HGR']:
                C=mapped(z[z.arm==arm],'c',ss,ids)
                for N in [meta.N.to_numpy(),broad]:
                    cases=[('association',q,alts,True)]
                    if band=='giants':cases.append(('gap',.9,[.5,.95],False))
                    for mode,p0,alt,tied in cases:
                        k+=1
                        for v in test(C,N,p0,q,alt,491018+k,tied):
                            rows.append(dict(cuts=tag,band=band,arm=arm,N=N.sum(),test=mode,**v))
    df=pd.DataFrame(rows)
    df.to_csv(root/'expanded.csv',index=False)
    print(df.query('N==15249 and test=="association"')[['cuts','band','arm','R','power3','expected_correct_or_flagged']].round(4).to_string(index=False))
if __name__=='__main__':main()
