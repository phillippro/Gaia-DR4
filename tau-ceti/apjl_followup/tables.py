"""Typeset reproducible numerical summaries from the tabulated reductions."""
from paths import *
from functools import lru_cache
D=R/'tables'
D.mkdir(exist_ok=True)
@lru_cache(None)
def tab(k):return out(k)
NAMES={'Tau Ceti':r'$\tau$ Cet','Delta Pav':r'$\delta$ Pav','Beta Hyi':r'$\beta$ Hyi','Tabit':r'$\pi^3$ Ori','Rana':r'$\delta$ Eri','Alpha Cir':r'$\alpha$ Cir'}
def texname(s):
    suffix=s.endswith(' OA')
    if suffix:s=s[:-3]
    return NAMES.get(s,s.replace(' ','~'))+(r' (OA)' if suffix else '')
def write(name,rows):
    (D/(name+'.tex')).write_text('\n'.join(rows)+'\n')
def tr(*f):return ' & '.join(str(x) for x in f)+r' \\'
def val(x,n=1,sign=False):
    if pd.isna(x):return r'\ldots'
    return ('$%'+('+' if sign else '')+'.'+str(n)+'f$')%x
def num(x,n=1):
    return ('$%.'+str(n)+'f$')%x if pd.notna(x) else r'\ldots'
def gain(x,n=0):return val(x,n,True)
def ci(b,se,d=1):
    return (r'$%.'+str(d)+r'f\pm%.'+str(d)+'f$')%(b,se)
def pilot():
    a=tab('named_astrometry').query("mode=='frozen' and method=='median' and nuisance=='five'")
    g=a.pivot(index='label',columns='model',values='gain_fixed')
    t=tab('velocity_test').query("series=='primary' and not slope").set_index('label')
    o=tab('orbits').set_index('label')
    z=tab('constant_cases').query("sample=='case'").set_index('label')
    rows=[]
    for i,name in enumerate(list(PILOTS)+['HIP '+str(k) for k in GIANTS]+['Beta Hyi OA','Alpha Cir','HD 33564','HD 113337']):
        if i in [5,8]:rows.append(r'\midrule')
        u=t.loc[name];q=o.loc[name];w=g.loc[name]
        a1=a.loc[(a.label==name)&(a.model=='raw')].iloc[0]
        f=texname(name)
        if name=='Beta Hyi' or name=='Beta Hyi OA':f+=r'$^\dagger$'
        if name=='Alpha Cir':f+=r'$^\ddagger$'
        if name=='HD 113337':f+=r'$^\star$'
        rows.append(tr(f,num(a1.G,2),num(q.P),num(q.alpha,3),num(z.loc[name,'cosine'],2),
                     gain(w.raw),gain(w.visits),int(u.N),num(u.K),ci(u.b,u.se,2 if name in PILOTS and name!='Delta Pav' else 1)))
    write('cases',rows)
if __name__=='__main__':pilot()


def pct(x):
    if pd.isna(x):return r'\ldots'
    return '%.1f'%(100*x)
def sig(x):
    if not np.isfinite(x):return r'\ldots'
    if x>=.001:return num(x,3)
    s,n=('%.2e'%x).split('e')
    return r'$%s\times10^{%d}$'%(s,int(n))
def rng(lo,hi,n=1):
    return (r'$[%.'+str(n)+r'f,\ %.'+str(n)+r'f]$')%(lo,hi)
def fraction(a,b):return '%d/%d'%(a,b) if b else r'\ldots'
def survey():
    w=tab('window_census')
    a=tab('archive_counts')
    rows=[]
    for key,label in [('two_m','Two-body main'),('two_s','Two-body supplementary'),('multi_m','Multiple main'),('multi_s','Multiple supplementary')]:
        d=a[a.family==key]
        g=w[(w.G=='all')&(w.family==key)&w.solution_type.isna()].iloc[0]
        rows.append(tr(label,*[f'{int(x):,}' for x in [d.n.sum(),d.period_values.sum(),g.nperiod,g.nsrc,g.ncentral,g.nsrc_central]]))
    write('inventory',rows)
    d=tab('denominators').query("run=='supp'")
    rows=[]
    for lo,hi,label in [(-2,2.81,r'$G<2.81$'),(2.81,3.81,r'$2.81\leq G\leq3.81$'),(3.81,4,r'$3.81<G<4$'),
                      (4,4.5,r'$4\leq G<4.5$'),(4.5,5,r'$4.5\leq G<5$'),(5,5.5,r'$5\leq G<5.5$'),(5.5,6,r'$5.5\leq G<6$')]:
        s=d[(d.gmin==lo)&(d.gmax==hi)].iloc[0]
        rows.append(tr(label,*[f'{int(k):,}' for k in [s.catalogue,s.with_pm,s.any_period,s.window,s.centre]],pct(s.centre/s.window)))
    write('magnitude',rows)
    q=tab('oa_census')
    rows=[]
    for family,side in [('supp','G<4'),('supp','4-6'),('main','4-6')]:
        h=q.query('run==@family and g==@side')
        for k in ['all','inside','blue','red']:
            t=h[h.colour==k]
            if t.empty:continue
            v=t.iloc[0]
            if k=='all' and rows:rows.append(r'\midrule')
            s=(('Supp.' if family=='supp' else 'Main')+(' $G<4$' if side=='G<4' else r' $4\leq G<6$')) if k=='all' else ''
            rows.append(tr(s,{'inside':'In range','all':'All','red':'Red','blue':'Blue'}[k],v.all_P,v.low,v.centre,v.high,v.window,v.strict))
    write('colors',rows)
    c=tab('contrasts').query("run=='supp' and adjust=='none'").set_index('test')
    rows=[]
    for key,lab in [('primary','Primary'),('strict','Strict sample'),('remove_prior_eight','Exclude eight cases'),
                    ('colour_interval','In color range'),('axis_snr_ge_5',r'Axis S/N $\ge5$'),('year_pm30',r'$365.25\pm30$ days'),
                    ('equal_log','Logarithmic intervals'),('without_candidates','Exclude candidate hosts')]:
        r=c.loc[key];rows.append(tr(lab,fraction(r.a,r.nlo),fraction(r.c,r.nhi),num(r.OR,2),rng(r.exact_lo,r.exact_hi,2),sig(r.fisher_p)))
    write('survey',rows)
    names={'C':'Equal visits','grouped':'Equal groups','balanced_fov':'Equal fields of view','fov1':'Field 1 alone','fov2':'Field 2 alone','omit_min':'Worst group deletion'}
    t=tab('projection_sensitivity')
    rows=[]
    for key,lab in names.items():
        h=t[(t.key==key)&t.middle].set_index('sample')
        w=[lab]
        for samp in ['extreme','external','fainter']:
            z=h.loc[samp]
            w.extend([fraction(z.pos,z.n),num(z['median'],3)])
        rows.append(tr(*w))
    write('sign',rows)
    rows=[]
    for v in tab('detector_counts').itertuples():
        if 'OA' not in v.family:continue
        rows.append(tr(v.family,r'$G<4$' if v.g=='G<4' else r'$4\leq G<6$','Central' if v.middle else 'Shoulders',v.n,
                   f'{v.visits:,}',f'{v.ccd:,}',f'{v.sat:,}',num(100.*v.sat/v.ccd,3),v.sat95))
    write('detector',rows)
def empirical():
    t=tab('eligible_checks')
    rows=[]
    for m,k in [('median','Median'),('weighted','Weighted')]:
        for model,lab in [('raw','Raw'),('old','Affine'),('visits','Visit')]:
            x=t[(t.model==model)&(t.method==m)].set_index('sample')
            v=x.loc['all'];ext=x.loc['external']
            rows.append(tr(k if model=='raw' else '',lab,gain(v.fixed_median,1),fraction(v.fixed_improve,v.n),
               gain(v.signed_median,1),fraction(v.signed_improve,v.n),gain(v.free_median,1),fraction(v.free_improve,v.n),
               fraction(ext.fixed_improve,ext.n)))
    write('calibration',rows)
    t=tab('calibrator_summary')
    rows=[]
    for name,lab in [('separate','Omit two overlaps'),('no_prior','Remove orbit hosts'),('screened','Screened subset')]:
        d=t[t.rule==name].set_index('method')
        w=[lab,int(d.ntrain.iloc[0])]
        for m in ['median','weighted']:
            v=d.loc[m]
            w.extend([gain(v.med_gain),rng(v.median_lo,v.median_hi,0),pct(v.all_negative)])
        rows.append(tr(*w))
    write('calboot',rows)
    rows=[]
    for kind in ['training','matched']:
        t=tab('power_intervals' if kind=='training' else 'matched_intervals')
        d=t[(t.period==0)&(t.event=='detected')&t.rule.isin(['conditional','separate'])]
        for bg,lab in [('constant','Measured intercept'),('zero','No offset'),('old','Affine offset'),('visits','Visit offset'),('observed','Unaltered data')]:
            a=d[d.background==bg].set_index(['method','model'])
            rows.append(tr(kind.capitalize() if bg=='constant' else '',lab,*[pct(a.loc[(m,k),'mean']) for m in ['median','weighted'] for k in ['raw','old','visits']]))
        if kind=='training':rows.append(r'\midrule')
    write('null',rows)
    rows=[]
    t=tab('matched_intervals').query("event=='recovered' and background=='constant'")
    for (alpha,period),a in t.groupby(['alpha','period']):
        v=a.set_index(['method','model'])
        z=v.loc[('median','visits-raw')]
        rows.append(tr(alpha,'%g'%period,*[pct(v.loc[(m,k),'mean']) for m in ['median','weighted'] for k in ['raw','old','visits']],
              gain(100*z['mean'],1),rng(z.lo*100,z.hi*100,1)))
    write('recovery',rows)
def rv_tables():
    rows=[]
    for v in tab('case_covariance').itertuples():
        if not v.used:
            rows.append(tr(texname(v.label),v.representation if pd.notna(v.representation) else '--',num(v.nom_K,0),r'\multicolumn{7}{l}{\quad Placeholder uncertainties. No draws used.}'))
        else:
            rows.append(tr(texname(v.label),v.representation,num(v.nom_K,0),int(v.accepted),*[num(x,0) for x in (v.K_q05,v.K_q50,v.K_q95)],
                   *[num(x,2) for x in (v.cos_q05,v.cos_q50,v.cos_q95)]))
    write('covariance',rows)
    rows=[]
    v=tab('velocity_test').query("series=='primary' and not slope").set_index('label')
    a=tab('phase_scan').query("mode=='two_sigma'")
    for s in a.itertuples():
        d=v.loc[s.label]
        rows.append(tr(texname(s.label),int(d.N),num(d.span,0),num(d.baseline,1),num(d.K,1),num(d.projected_K_rms,1),num(s.min_rms,1),num(s.upper,1),num(d.t4_K,2)))
    write('phase',rows)
    a=tab('rvs_checks').query('middle and G<4').sort_values('G')
    rows=[]
    for v in a.itertuples():
        rows.append(tr(int(v.HIP),num(v.G,2),num(v.cos_minus,2),v.n,v.groups,num(v.K/1000,2),ci(v.b/1000,v.se_group/1000,2),rng(v.min_delete/1000,v.max_delete/1000,2),gain(v.fixed_minus_null,1)))
    write('rvs',rows)
    a=tab('espresso_fixed').query("model=='offset'")
    rows=[]
    for tag in ['guard','narrow','uncut','HR11']:
        for prod in (['standard','telluric'] if tag=='guard' else ['standard']):
            for era in ['ESPRESSO18','ESPRESSO19','combined']:
                z=a[(a['sample']==tag)&(a['product']==prod)&(a.era==era)].iloc[0]
                lab={'guard':'1000','narrow':'200','uncut':'All','HR11':'HR11'}[tag]
                if prod=='telluric':lab='Telluric'
                if era=='combined' and (prod=='telluric' or tag!='guard'):continue
                rows.append(tr(lab if era=='ESPRESSO18' else '',era.replace('ESPRESSO','E'),int(z.nights),
                       num(z.rms0,2),ci(z.b,z.se,2),num(z.group_se,2),num(z.t4,2),num(z.free_K,2),num(z.se2,2)))
    write('espresso',rows)
    a=tab('espresso_transfer').query("sample=='guard' and era=='ESPRESSO19' and product=='standard' and model=='offset'")
    rows=[]
    for name,lab,p in [('K26','K26',385.2),('physical','Joint',363.577326246925),('HARPS','HARPS',361.5),('Lick','Lick',339.5),('DACE_shared','DACE HARPS',349.),('joint_RV','HARPS + Lick',363.)]:
        v=a[(a.source==name)&np.isclose(a.P,p)].iloc[0]
        rows.append(tr(lab,num(v.P,2),num(v.K,2),num(v.predicted,3),gain(v.gain,3),rng(v.min_gain,v.max_gain,3)))
    write('transfer',rows)
    a=tab('tau_peaks').query("window=='year'")
    rows=[]
    for v in a.itertuples():
        b={'base':'Standard','hip1':'Hip 1997','offset':'Free AL offset','cluster':'Group covariance'}[v.variant]
        rows.append(tr(v.method.capitalize(),v.model.capitalize(),b,num(v.P,2),num(v.alpha_mas,3),num(v.inc,1),num(v.K,2),gain(v.G_part,2),gain(v.H_part,2),gain(v.V_part,2)))
    write('tau',rows)
def field_tables():
    if not (OUT/'field_holdout_summary.tsv').exists():return
    names={'under':r'$G<2.81$','range':r'$2.81\le G\le 3.81$','edge':r'$3.81<G<4$','4.0':'4.0--4.5','4.5':'4.5--5.0','5.0':'5.0--5.5','5.5':'5.5--6.0'}
    t=tab('field_summary').set_index(['band','method'])
    q=tab('field_counts').set_index('band')
    s=tab('field_split_summary').set_index(['band','method','split'])
    rows=[];splits=[]
    for k,name in names.items():
        b=t.loc[(k,'median')];w=t.loc[(k,'weighted')]
        rows.append(tr(name,int(q.loc[k,'targeted']),int(b.n),int(b.negative),num(b['median'],0),rng(b.lo,b.hi,0),num(w['median'],0),int(b.annual),int(b.after)))
        z=[name]
        for typ in ['time','field']:
            u=s.loc[(k,'median',typ)]
            z.extend([int(u.n),num(u['first'],0),num(u.second,0),fraction(u.same,u.n)])
        splits.append(tr(*z))
    write('field',rows);write('split',splits)
    rows=[]
    q=tab('field_holdout_summary')
    for (m,k),v in q.groupby(['method','inside']):
        z=v.set_index('score')
        row=[m.capitalize(),'In range' if k else 'Outside',int(z.n.iloc[0])]
        for case in ['gain_old','gain_visits','increment']:
            y=z.loc[case]
            row.extend([gain(y['median'],1),int(y.pos)])
        row.append(rng(y.lo,y.hi,1))
        rows.append(tr(*row))
    write('fieldeval',rows)
def alignment_tables():
    d=tab('alignment_summary')
    rows=[]
    for p in [365.25,385.2]:
        for a in [300,600]:
            if rows:rows.append(r'\midrule')
            for n,sh in enumerate(['random','plus','minus']):
                r=d[(d.period==p)&(d.alpha==a)&(d['shape']==sh)&(d.method=='median')]
                fields=[str(p) if not n else '',str(a) if not n else '',['Isotropic',r'$+C_{\max}$',r'$-C_{\max}$'][n]]
                for ev in ['recovered','nearer']:
                    t=r[r.event==ev].set_index('model')
                    fields.extend(pct(t.loc[k,'mean']) for k in ['raw','old','visits','target'])
                rows.append(tr(*fields))
    write('aligned',rows)
def evidence():
    survey()
    empirical()
    rv_tables()
    field_tables()
    alignment_tables()
if __name__=='__main__':evidence()

