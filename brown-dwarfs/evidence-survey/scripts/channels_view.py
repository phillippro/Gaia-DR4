"""Matched channel and sampler controls. Output long-form tables first.
A proposed transfer across hosts holds B-A fixed. Interpret a conditional
likelihood ratio only alongside the odds of an extra orbit versus baseline.
"""
from robust_summary import *
import itertools
def gaia():
    rows=stack('tables/qc_*.csv')
    tests=stack('tables/qcbar_*.csv')
    out=[]
    for (k,j),g in group(rows,'key j').items():
        q={r['rep']:r for r in g}
        assert len(q)==len(g)
        rec=dict(key=k,model=j,old=g[0]['old'],new=g[0]['new'],n=len(g))
        join(rec,g,'shift inter new_ess maxw frac dense')
        out.append(rec)
    summary('qc_weights',out)
    changes=[]
    for (k,a,b),run in group(tests,'key lo hi').items():
        rec=dict(key=k,small=a,large=b,N=len(run),target=run[0]['hd'])
        join(rec,run,'old new delta direct')
        join(rec,run,'new_overlap eff_numerator eff_denominator ess0 ess1',[min],['min'])
        join(rec,run,'max0 max1',[max],['max'])
        rec.update(new_BF=exp(rec['new_mid']),original_BF=exp(rec['old_mid']))
        changes.append(rec)
    summary('gaia_effect',changes)
    out=[]
    for (k,),g in group(stack('young/tables/strict_strict*.csv'),'target').items():
        def pairs(x):return {i:{int(r['j']):float(r['lnZ']) for r in y} for (i,),y in group(x,'rep').items()}
        cases=pairs(g)
        if len(cases)!=2 or any(len(w)!=5 for w in cases.values()):continue
        v={j:lse([z[j] for z in cases.values()])-log(len(cases)) for j in range(5)}
        row=dict(key=k,repeats=len(cases),**gaps(v))
        join(row,g,'ess noise_eff',[min],['min'])
        join(row,g,'maxweight peak_noise',[max],['max'])
        join(row,[gaps(u) for u in cases.values()],'ln_A0 ln_B0 ln_AB_A')
        out.append(row)
    summary('gaia_young',out)
def gq():
    def concat(tag):
        data=[]
        for prefix,method in [('','nested'),('qc_','nested'),('smc_','tempered')]:
            for row in stack('young/tables/'+prefix+tag+'_[0-9]*.csv'):data.append(dict(**row,sampler=method))
        return data
    raw=concat('gq')
    br=concat('conditional');u=concat('assignment')
    prep=[];cells=[];switch=[];joint=[]
    for (case,method,j),g in group(raw,'case sampler j').items():
        row=dict(case=case,sampler=method,model=j,n=len(g),live=sum(floats(g,'live')))
        join(row,g,'lnZ MB50 ma50 gray50 velocity50 B0mass50 B0P50 B0K50 B1mass50 B1P50 B1K50')
        join(row,g,'ess ancestry',[min],['min'])
        prep.append(row)
    for k,g in group(br,'case sampler small bin lo hi lowF highF').items():
        row=dict(zip('case sampler small bin lo hi lowF highF'.split(),k))
        join(row,g,'lnBF delta_nested posterior m50 m95 m_sini50 K50 alpha50 P50 f50 jitter50')
        join(row,g,'overlap eff0 eff1',[min],['min'])
        row.update(n=len(g),usable=sum(floats(g,'usable')),prior=g[0]['prior'])
        if 'lnBF_mid' in row:
            row['BF']=exp(row['lnBF_mid']);row['width']=row['lnBF_hi']-row['lnBF_lo']
        cells.append(row)
    for (c,m,s,r),g in group(u,'case sampler stellar region').items():
        row=dict(case=c,sampler=m,stellar=s,region=r,n=len(g))
        join(row,g,'lnBF nested B_A50 B_B50 B_Gaia50 B_KPIC50 A_Gaia50 A_KPIC50 B_total50')
        join(row,g,'overlap eff0 eff1',[min],['min'])
        join(row,g,'A_maxerr B_maxerr',[max],['max'])
        if 'lnBF_mid' in row:row.update(BF=exp(row['lnBF_mid']))
        switch.append(row)
    for (c,m),g in group(raw,'case sampler').items():
        q=group(g,'j')
        joint_z={int(k[0]):lse(floats(v,'lnZ'))-log(len(v)) for k,v in q.items()}
        if 2 not in joint_z or 0 not in joint_z:continue
        a=dict(case=c,sampler=m,runs=min(map(len,q.values())))
        if set(range(4))<=set(joint_z):a.update(gaps(joint_z))
        else:a.update(ln_B0=joint_z[2]-joint_z[0])
        for i,e in [('0','B0'),('1','AB_A')]:
            for r in cells:
                if r['case']==c and r['sampler']==m and r['small']==i and r['bin']=='full':
                    a.update({e+'_'+z:r[z] for z in ['lnBF_mid','lnBF_lo','lnBF_hi','overlap_min','BF','n','usable']})
        joint.append(a)
    summary('gq_fits',prep);summary('gq_contrasts',joint);summary('gq_cells',cells);summary('gq_attribution',switch)
def switches():
    out=[];plans=[]
    masks=stack('tables/apportion_mask_*.csv')
    for (k,),g in group(masks,'group').items():
        rows={int(v['mask']):v for v in g}
        assert len(rows)==16
        for r in ['lnZ']+['rep'+str(i) for i in range(int(g[0]['nrep']))]:
            z={b:float(x[r]) for b,x in rows.items()}
            baseline=float(rows[0]['lnZ'])-float(rows[0]['ln0'])
            if r!='lnZ':
                reps=read('tables/apportion_runs_'+k+'.csv')
                baseline=float(next(v['repnull'] for v in reps if v['rep']==r[3:]))
            a=dict(group=k,band=g[0]['band'],summary=r,ln_BA=z[0]-z[15],ln_B0=z[0]-baseline,ln_A0=z[15]-baseline)
            cumul=0.
            for i,channel in enumerate(['Gaia','Hip','RV','c']):
                bit=1<<i;dif=[]
                for order in itertools.permutations([1,2,4,8]):
                    rest=sum(order[:order.index(bit)])
                    dif.append(z[rest]-z[rest+bit])
                a[channel+'_first']=z[0]-z[bit]
                a[channel+'_last']=z[15-bit]-z[15]
                a[channel+'_share']=sum(dif)/len(dif)
                a[channel+'_min']=min(dif);a[channel+'_max']=max(dif)
                cumul+=a[channel+'_share']
            assert abs(cumul-a['ln_BA'])<1.e-8
            out.append(a)
        p=out[-1-int(g[0]['nrep'])].copy()
        join(p,out[-int(g[0]['nrep']):],'ln_BA ln_B0 ln_A0 Gaia_share Hip_share RV_share c_share',[min,max],['min','max'])
        p['largest_spread']=max(floats(g,'spread'))
        p.update(BF_BA=exp(p['ln_BA']),BF_B0=exp(p['ln_B0']))
        for b,lab in [(0,'B'),(15,'A')]:
            p.update({lab+'_'+v:rows[b][v] for v in ['P50','B50','A50','alpha50','K50','under1deg','above13']})
        plans.append(p)
    summary('localized_repeats',out);summary('localized',plans)
if __name__=='__main__':gaia();gq();switches()
