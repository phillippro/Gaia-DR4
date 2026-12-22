"""Reproduce operating points. Fits are read as float64 from Parquet, not rounded CSVs."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import numpy as np,pandas as pd
import json,sys
D=Path(__file__).resolve().parent;R=D.parent
FROZEN=json.load(open(R/'mixed/cuts.json'))['ML4']
NBOOT=2000

def threshold(negative,k):
    """Strict > next excluded negative. Never split boundary ties silently."""
    z=np.asarray(negative)
    assert 0<=k<len(z) and np.isfinite(z).all()
    th=np.partition(z,len(z)-1-k)[len(z)-1-k]
    return float(th)
def scores(t):
    y=t.positive.to_numpy(bool);p=t.P.to_numpy(float)
    oo=t.oo.to_numpy(bool);ml=t.ml.to_numpy(float)
    op=t.oo_period.to_numpy(float);mp=t.ml_period.to_numpy(float)
    oc=(abs(op/p-1)<.05)&y;mc=(abs(mp/p-1)<.05)&y
    return y,p,oo,ml,op,mp,oc,mc

def base(t,cut=None,tag='global',name='all'):
    y,p,o,v,op,mp,oc,mc=scores(t)
    if cut is None:cut=threshold(v[~y],int(o[~y].sum()))
    m=(v>cut)
    res=dict(protocol=tag,group=name,hosts=t.source_id.nunique(),n_neg=int((~y).sum()),n_pos=int(y.sum()),
             cut=float(cut) if np.ndim(cut)==0 else np.nan)
    for k,take,good,P in [('oo',o,oc,op),('ml',m,mc,mp)]:
        tp=int((take&y).sum());fp=int((take&~y).sum());ok=int((take&good).sum())
        res.update({k+'_'+key:z for key,z in dict(fp=fp,tp=tp,correct=ok,correct1=int((take&y&(abs(P/p-1)<.01)).sum()),
          fpr=fp/(~y).sum(),detection=tp/y.sum(),recovery=ok/y.sum(),purity_P=ok/tp if tp else np.nan,
          unfiltered_match=int(good.sum()),half=int((take&y&(abs(P/p/.5-1)<.05)).sum()),twice=int((take&y&(abs(P/p/2-1)<.05)).sum())).items()})
    for label,u,w in [('detect',y&m,y&o),('period',m&mc,o&oc)]:
        res[label+'_both']=int((u&w).sum());res[label+'_mlonly']=int((u&~w).sum());res[label+'_ooonly']=int((w&~u).sum())
    res['fpr_tie_shortfall']=res['oo_fp']-res['ml_fp']
    return res

def bootstrap(t,cluster,seed=122239):
    y,p,o,v,op,mp,oc,mc=scores(t)
    groups,g=np.unique(t[cluster].to_numpy(),return_inverse=True)
    s=len(groups);rng=np.random.default_rng(seed)
    w=rng.multinomial(s,np.ones(s)/s,NBOOT).astype('int32')
    def cnt(q):return w@np.bincount(g[q],minlength=s)
    pos=cnt(y);k=cnt(o&~y)
    neg_order=np.flatnonzero(~y);neg_order=neg_order[np.argsort(-v[neg_order])]
    top=min(len(neg_order),max(200,int(k.max())*4+200))
    cuts=[]
    for i in range(0,NBOOT,50):
        wt=w[i:i+50];budget=k[i:i+50]
        cum=np.cumsum(wt[:,g[neg_order[:top]]],axis=1,dtype=np.int32)
        for j,row in enumerate(cum):
            a=np.searchsorted(row,budget[j],side='right')
            if a>=top:
                a=np.searchsorted(np.cumsum(wt[j,g[neg_order]]),budget[j],side='right')
            cuts.append(v[neg_order[a]])
    cuts=np.asarray(cuts)
    dist={'cut':cuts}
    order=np.argsort(g,kind='stable')
    groupsplit=np.split(order,np.flatnonzero(np.diff(g[order]))+1)
    for label,oo,mask in [('detection',o&y,y),('recovery',o&oc,mc)]:
        dist['oo_'+label]=cnt(oo)/pos
        u=np.zeros(NBOOT)
        for i,ix in enumerate(groupsplit):
            vals=np.sort(v[ix][mask[ix]])
            u+=w[:,i]*(len(vals)-np.searchsorted(vals,cuts,side='right'))
        dist['ml_'+label]=u/pos
        dist['delta_'+label]=u/pos-dist['oo_'+label]
    return [dict(cluster=cluster,n_clusters=s,metric=k,n_boot=NBOOT,lo=np.quantile(val,.025),median=np.median(val),hi=np.quantile(val,.975)) for k,val in dist.items()]

def evaluate(t,name):
    assert len(t)==200000 and t.positive.sum()==100000 and t.source_id.dtype=='int64'
    y,p,o,v,op,mp,oc,mc=scores(t)
    assert t['hash'].notna().all() and np.isfinite(v).all()
    f=base(t);th=f['cut'];assert f['oo_fp']==f['ml_fp']
    res=[f,base(t,FROZEN,'frozen')]
    # Prospective check, leave each entire sky area or old template out of the threshold calculation.
    groupkey='source_id' if name=='legacy' else 'region'
    c=np.empty(len(t));check=[]
    for g in t[groupkey].unique():
        mask=(t[groupkey]==g).to_numpy()
        tr=(~mask)&(~y)
        th1=threshold(v[tr],int(o[tr].sum()))
        c[mask]=th1
        check.append(base(t[mask],th1,'holdout',str(g)))
    res.append(base(t,c,'held_out'))
    pd.DataFrame(check).to_csv(D/f'{name}_holdout.csv',index=False)
    # Secondary operating point of the original procedure before the final catalog filters.
    pre=t.copy();pre['oo']=pre.first_pass.astype(bool)
    res.append(base(pre,None,'first_pass'))
    for key in (['noise','g_bin','p_bin','m_bin','region'] if name=='field' else ['noise','p_bin']):
        for keyval,b in t.groupby(key):
            subset=f'{key}_{keyval}'
            # For legacy there is no physically defined period in a negative.
            if key=='p_bin' and name=='legacy':
                b=pd.concat([b[b.positive],t[~t.positive]],ignore_index=True)
            res.append(base(b,th,'global',subset))
            res.append(base(b,None,'within',subset))
    if name=='field':
        for keys,b in t.groupby(['g_bin','p_bin','m_bin']):
            res.append(base(b,th,'cells','_'.join(map(str,keys))))
        for key in ['g_bin','p_bin','m_bin']:
            for j in range(5):
                if key=='g_bin' and j==4:continue
                mask=t[key]==j
                res.append(base(t[mask],c[mask],'held_out',f'{key}_{j}'))
        for (i,j),b in t.groupby(['p_bin','m_bin']):
            res.append(base(b,th,'mass_period',f'{i}_{j}'))
        host=pd.read_csv(D/'layout.csv')
        for key,ids in [('preferred',host[host.preferred]),('parallax_distance',host[host.distance_source!='gspphot'])]:
            b=t[t.source_id.isin(ids.source_id)]
            if len(b)>0:res.append(base(b,th,'sensitivity',key))
    else:
        for target in [1000,100]:
            res.append(base(t,threshold(v[~y],target),f'ml_{target}'))
    s=pd.DataFrame(res)
    s.to_csv(D/f'{name}_summary.csv',index=False)
    print(name,s.iloc[:4][['protocol','n_neg','cut','ml_fp','oo_fp','ml_tp','oo_tp','ml_correct','oo_correct']].to_string(index=False),flush=True)
    bands=bootstrap(t,groupkey)
    if name=='field':bands+=bootstrap(t,'source_id',seed=122277)
    pd.DataFrame(bands).to_csv(D/f'{name}_intervals.csv',index=False)
    # A table of complementary correct detections, aliases and rejected true periods.
    z=t[['source_id','trial','positive','noise','G','region','P','oo','oo_period','ml','ml_period','reason']].copy()
    z['ml_selected']=v>th;z['ml_correct']=mc&(v>th);z['oo_correct']=o&oc;z['ml_held_out']=v>c
    z['cut_held_out']=c;z['ml_period_match']=mc;z['oo_period_match']=oc
    z['oo_screen_match']=oc&~o
    z.groupby(['noise','positive','oo','ml_selected','oo_correct','ml_correct','reason'],dropna=False).size().rename('n').to_csv(D/f'{name}_overlap.csv')
    z[['source_id','trial','ml_selected','ml_correct','oo_correct','ml_held_out','cut_held_out','ml_period_match','oo_period_match']].to_parquet(D/f'{name}_decisions.parquet',index=False,compression='zstd')
    return th

def dark_vs_light(full,cut):
    l=full[full.kind==2].copy()
    d=full[full.kind==1].copy()
    z=l.merge(d,on=['source_id','pair'],validate='one_to_one',suffixes=('_l','_d'))
    assert len(z)==len(l)
    for k in ['P','q','m2_mj','m_bin','G','noise','phase','cos_i']:assert (z[k+'_l']==z[k+'_d']).all()
    z['ratio']=z.a0_l/z.a0_d
    z['q_bin']=np.searchsorted([.25,.5,.75,.9],z.q_d,side='right')
    out=[]
    for g,b in [('all',z)]+[(f'{k}_{j}',b) for k in ['q_bin','m_bin_d','g_bin_d'] for j,b in z.groupby(k)]:
        row=dict(group=g,n=len(b),hosts=b.source_id.nunique(),median_amp_ratio=b.ratio.median(),median_flux=b.flux_l.median())
        for tag in ['l','d']:
            for m in ['oo','ml']:
                select=(b['oo_'+tag]==1 if m=='oo' else b['ml_'+tag]>cut).to_numpy()
                ok=select&(abs(b[m+'_period_'+tag].to_numpy()/b.P_d.to_numpy()-1)<.05)
                row[f'{m}_{tag}_det']=select.mean();row[f'{m}_{tag}_correct']=ok.mean()
                row[f'{m}_{tag}_n']=int(ok.sum())
        out.append(row)
    pd.DataFrame(out).to_csv(D/'flux_sensitivity.csv',index=False)

def main(mode):
    if mode=='legacy':
        t=pd.read_parquet(D/'legacy_pairs.parquet')
        t['p_bin']=pd.cut(t.P,[10,100,365.25,1000,2000,4000],labels=False,right=False)
        evaluate(t,mode)
    else:
        t=pd.read_parquet(D/'field_pairs.parquet')
        assert not t.duplicated(['source_id','trial']).any()
        assert (t.error.ne('')==t.status.eq('failed')).all() and t.loc[t.status.eq('failed'),'oo'].eq(0).all() and (t.G<16).all()
        u=t[t.kind!=2].copy()
        assert u.groupby(['kind','g_bin','p_bin','m_bin','noise']).size().eq(500).all()
        assert u.groupby(['source_id','pair']).size().eq(2).all()
        assert (u.positive==(u.kind==1)).all()
        th=evaluate(u,mode)
        dark_vs_light(t,th)
if __name__=='__main__':
    for v in sys.argv[1:] or ['legacy','field']:main(v)
