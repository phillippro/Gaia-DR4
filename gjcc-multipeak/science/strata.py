"""Regional paired bootstrap of subgroup differences, always reusing the global FPR rule.
The same simulated orbits and sky partitions are retained for both classifiers.
"""
from evaluate import D,NBOOT,scores,np,pd
def calibrate(t):
    clusters,g=np.unique(t.region.to_numpy(),return_inverse=True)
    k=len(clusters);assert k==13
    rng=np.random.default_rng(122239)
    w=rng.multinomial(k,np.full(k,1/k),NBOOT).astype('i4')
    neg=t[~t.positive]
    m=g[~t.positive]
    fp=w@np.bincount(m[neg.oo==1],minlength=k)
    u=neg.ml.to_numpy()
    rank=np.argsort(-u)
    top=min(len(neg),int(fp.max()*8)+800)
    cuts=np.zeros(NBOOT)
    for j in range(0,NBOOT,32):
        cum=np.cumsum(w[j:j+32,m[rank[:top]]],axis=1)
        for k0,v in enumerate(cum):
            i=j+k0
            nth=np.searchsorted(v,fp[i],side='right')
            if nth>=top:nth=np.searchsorted(np.cumsum(w[i,m[rank]]),fp[i],side='right')
            cuts[i]=u[rank[nth]]
    return w,cuts,g

def main():
    t=pd.read_parquet(D/'field_pairs.parquet')
    t=t[t.kind<2].copy()
    w,cut,g=calibrate(t)
    t['sky']=g
    b=t[t.positive].copy()
    b['snrbin']=np.searchsorted([.3,1.,3.,10.],b.snr,side='right')
    b['eccbin']=np.searchsorted([.3,.6],b.e,side='right')
    _,_,o,v,op,mp,oc,mc=scores(b)
    b['o1']=o&(abs(op/b.P-1)<.01); b['m1']=abs(mp/b.P-1)<.01
    b['o5']=o&oc; b['m5']=mc
    s=pd.read_csv(D/'field_summary.csv',float_precision='round_trip')
    th=s.iloc[0].cut
    def run(tag,h):
        ids=h.sky.to_numpy()
        def count(mask):return w@np.bincount(ids[mask],minlength=w.shape[1])
        denominator=count(np.ones(len(h),bool))
        d=dict(group=tag,stars=h.source_id.nunique(),n=len(h),n_regions=h.sky.nunique(),n_valid=int((denominator>0).sum()),
               snr_med=float(h.snr.median()),a0_med_mas=float(h.a0.median()),e_med=float(h.e.median()))
        valid=denominator>0
        for measure,cond_o,cond_ml in [('detection',h.oo.eq(1),h.positive),('recovery',h.o5,h.m5),('strict',h.o1,h.m1)]:
            ml_n=np.zeros(NBOOT)
            for c,sub in h[cond_ml].groupby('sky'):
                sc=np.sort(sub.ml.to_numpy())
                ml_n+=w[:,c]*(len(sc)-np.searchsorted(sc,cut,side='right'))
            delta=(ml_n-count(cond_o))[valid]/denominator[valid]
            oo_r=cond_o.mean();ml_r=(cond_ml&(h.ml>th)).mean()
            d['oo_'+measure]=oo_r;d['ml_'+measure]=ml_r;d['delta_'+measure]=ml_r-oo_r
            d['lo_'+measure],d['hi_'+measure]=np.quantile(delta,[.025,.975])
        return d
    rows=[run('all',b)]
    for k in ['noise','g_bin','p_bin','m_bin','snrbin','eccbin']:
        for v,x in b.groupby(k):
            rows.append(run(f'{k}_{v}',x))
    for (pi,mi),x in b.groupby(['p_bin','m_bin']):
        rows.append(run('pm_'+str(pi)+'_'+str(mi),x))
    df=pd.DataFrame(rows)
    orig=pd.read_csv(D/'field_intervals.csv')
    for metric in ('detection','recovery'):
        val=orig[(orig.cluster=='region')&(orig.metric=='delta_'+metric)].iloc[0]
        assert np.isclose(val.lo,df.iloc[0]['lo_'+metric]) and np.isclose(val.hi,df.iloc[0]['hi_'+metric])
    df.to_csv(D/'field_strata.csv',index=False)
    print(df.iloc[:3][['group','delta_recovery','lo_recovery','hi_recovery']])
if __name__=='__main__':main()
