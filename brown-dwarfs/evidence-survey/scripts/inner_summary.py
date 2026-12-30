"""Report the Gl 229 conditional tests without counting exposures twice.

Use ratios of integrated likelihoods for a third body on B against Ba+Bb.
Match the primary model, data, ephemeris and calibration every time. Combine
replicates in likelihood units while preserving the separate ratios and all
weight diagnostics. Medians of parameter summaries are typical independent
runs, never quantiles formed by merging chains or averaging error bars.
"""
from robust_summary import *
def stages():
    for q in sorted((D/'gl229').glob('phases*')):
        if not q.is_dir():continue
        s=q.name[7:] if q.name!='phases' else 'public_utc'
        yield s,str(q.relative_to(D))+'/'
def combine(a):
    return lse(a)-log(len(a))
def orbit():
    out=[]
    for sample,p in stages():
        for fn in sorted(D.glob(p+'binary_*.csv')):
            d=read(fn)
            h=d[0]
            r=dict(sample=sample,**{k:h.get(k,'') for k in ('model','variant','task','live','alg','seed','lnZ','lnZe','ess','files','epochs','channels')})
            for q in d:
                for v in ['q16','q50','q84']:
                    r[q['param']+v[1:]]=q[v]
            out.append(r)
    summary('gl_inner',out)
def correction():
    out=[];joint=[]
    for sample,p in stages():
        a=stack(p+'cm_*.csv')
        dct=group(a,'kind mode it rep sat')
        for key,g in group(a,'kind mode it rep').items():
            z={r['variant']:r for r in g if r['sat']=='0'}
            b={r['variant']:r for r in g if r['sat']=='1'}
            if not (z and b):continue
            for variant,r in b.items():
                q=z.get(variant)
                if not q:
                    assert variant in ['flat_mass','peri4','peri5'],variant
                    q=z['half300']
                assert float(r['baseZ'])==float(q['baseZ'])
                row=dict(sample=sample,kind=key[0],mode=key[1],iteration=key[2],rep=key[3],
                     variant=variant,ref_variant=q['variant'],baseZ=float(r['baseZ']),
                     ln0=float(q['ln']),ln1=float(r['ln']),lnBF=float(r['ln'])-float(q['ln']))
                row.update(BF=exp(row['lnBF']),min_effective=min(float(x['ess']) for x in (q,r)),
                    min_wide=min(float(x['ess_wide']) for x in (q,r)),peak_weight=max(float(x['maxw']) for x in (q,r)),
                    max_wide=max(float(x['maxwide']) for x in (q,r)))
                for j,a0 in enumerate((q,r)):
                    for par in ('Pbin50','pair50','total50','f50','J50','mean_scale'):
                        row['H%d_%s'%(j,par)]=a0.get(par,'')
                row.update({k:r.get(k,'') for k in ('P05','P16','P50','P84','P95','m05','m16','m50','m84','m95','under165','under4','above1','above2')})
                out.append(row)
    summary('gl_compared',out)
    for key,g in group(out,'sample kind mode iteration variant').items():
        assert len(set(r['rep'] for r in g))==len(g)
        w=[r['baseZ'] for r in g]
        logz=[combine([r['ln'+str(j)]+r['baseZ'] for r in g]) for j in (0,1)]
        v=logz[1]-logz[0]
        row=dict(sample=key[0],kind=key[1],mode=key[2],iteration=key[3],variant=key[4],n=len(g),
                 log_evidence_difference=v,ratio=exp(v),ratio_min=min(r['BF'] for r in g),ratio_max=max(r['BF'] for r in g),
                 log_mean_ratio=combine([r['lnBF'] for r in g]),ln0=logz[0],ln1=logz[1],baseZ=combine(w))
        join(row,g,'min_effective min_wide',[min],[''])
        join(row,g,'peak_weight max_wide',[max],[''])
        join(row,g,'P16 P50 P84 m16 m50 m84 H0_pair50 H1_pair50 H0_J50 H1_J50 H0_mean_scale H1_mean_scale under4 above2',[median],['typical'])
        row['caution']=int(len(g)<2 or row['min_wide']<50 or row['max_wide']>.08 or row['ratio_max']/row['ratio_min']>1.5)
        joint.append(row)
    summary('gl_ratio',joint)
def blind():
    rows=[]
    for t,p in stages():
        for f in sorted(D.glob(p+'blind_*csv')):
            if f.name.startswith('blind_checks'):continue
            rows.extend(read(f))
    out=[]
    keys='sample target kind mode it rep trial held_out'
    for key,g in group(rows,keys).items():
        a={r['sat']:r for r in g}
        if len(a)!=2:continue
        assert len(g)==2
        row=dict(zip(keys.split(),key))
        z=[float(a[ix]['ln']) for ix in '01']
        s=[float(a[ix]['ln_predictive']) for ix in '01']
        row.update(files=g[0]['files'],tm=g[0].get('tm',''),ln_train=z[1]-z[0],
                   ln_prediction=s[1]-s[0],ln_after=z[1]-z[0]+s[1]-s[0],BF_change=exp(s[1]-s[0]),
                   ess_min=min(floats(g,'ess_update')),max_weight=max(floats(g,'max_update')),
                   max_err=max(floats(g,'jitter_error')))
        row['caution']=int(row['ess_min']<50 or row['max_weight']>.10 or row['max_err']>.02)
        for ix,v in a.items():
            for k in ['east16','east50','east84','north16','north50','north84','jitter_mode_avg']:
                row['H'+ix+'_'+k]=v.get(k,'')
        out.append(row)
    summary('gl_blind',out)
def stable():
    out=[]
    for t,p in stages():
        for file in sorted(D.glob(p+'coherent_paired_*.csv')):
            g=read(file)
            if int(g[0]['batch'])>=90:continue
            assert len(set(r['sample'] for r in g))==len(g)
            live=[r for r in g if not r['screen']]
            if not live:continue
            h=live[0]
            s=floats(live,'delta_total')
            a=lse(s);w=[exp(r-a) for r in s]
            row=dict(sample=t,kind=h['kind'],mode=h['mode'],it=h['it'],sat=h['sat'],rep=h['rep'],
                     batch=h['batch'],years=h['until'],n=len(g),kept=len(live),fraction=len(live)/len(g),
                     min_int=min(s),max_int=max(s),ln_weight=a-log(len(g)),ess=1./sum(v*v for v in w),maxw=max(w),
                     median_change=median(s),median_if_zero=median(s+[float('-inf')]*(len(g)-len(live))))
            join(row,live,'dl oct_error energy maxrv dscan dv dc dimage dxy',[max],['max'])
            join(row,live,'delta_A delta_im delta_cp delta_rv mass inner oct1_rel oct4_rel oct_delta',[median],['mid'])
            out.append(row)
    summary('gl_consistency',out)
def run():
    orbit();correction();blind();stable()
if __name__=='__main__':run()

