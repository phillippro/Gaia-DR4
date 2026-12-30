from summary_views import *
def gl():
    data=cat(T,'gl_physical_*.csv')
    assert len(data)==1152
    out=[]
    for (m,name),q in data.groupby(['model','group']):
        o=q[q.survived==1];r=q.dropna(subset=['alt_stability'])
        row=dict(model=m,group=name,n=len(q),survived=len(o),frac=len(o)/len(q),rerun=len(r),
             agree=int((r.alt_stability==r.survived).sum()),energy_max=o.err_energy.max(),
             ok_min_years=o.years.min(),tested=q.row.size)
        for key in ['period','mass','ratio','minperi','peak_e','relative_ptp','common_ptp','short_common','short_rel']:
            for f in [5,16,50,84,95,99]:
                row[key+str(f)]=o[key].quantile(f/100.)
        for event in ['binary','companion','inner contact','Escape','Encounter']:
            row['fail_'+event.replace(' ','_')]=int((q.event==event).sum())
        out.append(row)
    assert len(out)==6 and sum(r['n'] for r in out)==1152
    p=save('gl_stability',out)
    print(p[['model','group','survived','rerun','agree','energy_max','relative_ptp95','common_ptp95','short_common95']].round(4).to_string(index=False))
def anchors():
    t=cat(T,'anchor_??.csv').set_index('i',drop=False)
    assert len(t)==37
    # Numeric period-band labels in single-row CSVs also need string keys.
    t[['a','b']]=t[['a','b']].astype(str)
    ref=dataframe(T/'double_summary.csv')
    sky=ref[(ref.rep==-1)&(ref.variant=='original')].iloc[0]
    import math
    w0=math.log(124./120.)/math.log(100.)
    p=[10.,120.,124.,430.,510.,560.,600.,640.,1000.]
    parts=['short','c','middle','471','526','579','620','long']
    odds=dict(zip(parts,np.diff(np.log(p))/np.log(100.)))
    odds['gap']=1.-w0
    def get(j,a,b='none',m='main',s='all'):
        q=t[(t.j==j)&(t.a==a)&(t.b==b)&(t.mass==m)&(t.subset==s)]
        assert len(q)==1,(j,a,b,m,s,len(q))
        return q.iloc[0]
    def combine(rows,weights):
        assert abs(sum(weights)-1.)<1.e-9
        a=np.array([x.logz for x in rows])
        v=np.stack([np.array([x.z1,x.z2]) for x in rows])
        z=logsumexp(a+np.log(weights))
        reps=logsumexp(v+np.log(weights)[:,None],axis=0)
        return z,np.exp(a+np.log(weights)-z),reps
    out=[]
    for j in (1,3):
        for m in ('main','small','combined'):
            pieces=[];weights=[]
            for a in ('c','gap'):
                if m in ('main','small'):
                    pieces.append(get(j,a,m=m));weights.append(odds[a])
                else:
                    rho=math.log(10.)/math.log(13./.003)
                    pieces.extend([get(j,a,m='main'),get(j,a,m='small')])
                    weights.extend([odds[a]*(1-rho),odds[a]*rho])
            z,prob,r=combine(pieces,weights)
            d=dict(model=j,method=m,logz=z,delta0=z-sky.M0,prob_c=sum(b for v,b in zip(pieces,prob) if v.a=='c'),
                 first=r[0],second=r[1],spread=np.ptp(r),max_stratum_spread=max(v.spread for v in pieces))
            if j==3:
                for key in ['rvshift_var','rvshift_shared']:
                    d[key]=logsumexp([v[key]+np.log(b) for v,b in zip(pieces,prob)])
            out.append(d)
    a=[get(1,u) for u in parts]
    z,q,r=combine(a,[odds[p] for p in parts])
    out.append(dict(model=1,method='separate',logz=z,delta0=z-sky.M0,prob_c=q[1],
                    first=r[0],second=r[1],spread=np.ptp(r),max_stratum_spread=max(v.spread for v in a)))
    rone=[]
    for row,v in zip(a,q):
        rone.append(dict(planet=1,label=row.a,prior=odds[row.a],posterior=v,delta0=row.logz-sky.M0))
    # Symmetric AA prior. A period in 120–124 d occurs in either label.
    idx=[get(4,'c',s) for s in parts]+[get(4,'gap','gap')]
    weights=[(1 if s=='c' else 2)*w0*odds[s] for s in parts]+[(1.-w0)**2]
    z,q,r=combine(idx,weights)
    out.append(dict(model=4,method='symmetric',logz=z,delta0=z-sky.M0,prob_c=1.-q[-1],
                    first=r[0],second=r[1],spread=np.ptp(r),max_stratum_spread=max(v.spread for v in idx)))
    for row,v,prior in zip(idx,q,weights):
        rone.append(dict(planet=2,label=row.b,prior=prior,posterior=v,delta0=row.logz-sky.M0,
                    delta_c=row.logz-get(1,'c').logz))
    checks=[]
    for subset in ['all','noPFS','noHARPS','noHIRES']:
        z0=sky.M0 if subset=='all' else get(0,'none',s=subset).logz
        yr=get(1,'yr',s=subset);c=get(1,'c',s=subset)
        d=dict(instruments=subset,focus=c.logz-z0,annual=yr.logz-z0,vs_annual=c.logz-yr.logz,
               period_low=c.A0_p16,period=c.A0_p50,period_high=c.A0_p84,K=c.A0_K50,frac_lt=c.fraction_shorter_year3)
        if subset=='all':
            d['at12193']=get(1,'lit').logz-z0
            d['c_circ']=get(1,'c',m='circular').logz-z0
            d['yr_circ']=get(1,'yr',m='circular').logz-z0
        else:
            d['held_c']=get(1,'c').logz-sky.M0-d['focus']
            d['held_yr']=get(1,'yr').logz-sky.M0-d['annual']
        checks.append(d)
    out=save('gl_partition',out)
    save('gl_aliases',rone)
    save('gl_instruments',checks)
    x=save('gl_anchor_fits',t)
    return out
if __name__=='__main__':
    gl()
    if len(list(T.glob('anchor_??.csv')))==37:anchors()
