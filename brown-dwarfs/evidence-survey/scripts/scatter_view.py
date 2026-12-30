"""Check CD−35 2722 with continuous sky calibrations and sky-only controls.

For nested evidence repeats we average Z rather than log Z. When different
calibrations describe the same observations, normalize their posterior model
weights. Compare only the same prior measure and observations in a ratio.
An endpoint importance ratio with effectively no overlap cannot identify
the host. A second table uses intermediate distributions and Bennett's
identity for that purpose.
"""
from two_summary import *
def scatter():
    results=[];pars=[]
    raw=stack('spectral/scatter_*_*_[0-9]*.csv')
    for key,rows in sorted(group(raw,'input law prior common').items()):
        idx={(int(x['model']),int(x['rep'])):x for x in rows}
        assert len(idx)==len(rows)
        if len(rows)<8:continue
        tag=dict(zip('input law prior common'.split(),key))
        def calc(f=None,t=None):
            St={}
            for j in range(4):
                def value(r):
                    d=idx[j,r]
                    return float(d['Z'])+(float(d[f]) if f else 0.)
                St[j]=logavg([value(r) for r in (0,1)]) if t is None else value(t)
            return St
        z=calc();r=dict(**tag,**gaps(z))
        r.update({'Z'+str(j):v for j,v in z.items()})
        split=[gaps(calc(t=i)) for i in [0,1]]
        join(r,split,'ln_A0 ln_B0 ln_AB_A ln_mixed',[min,max],['min','max'])
        for name,add in [('quadrature','quad_diff'),('nested','direct_delta')]:
            # Half-order check has sign Z48 - Z24.
            u=calc(add)
            if name=='quadrature':u={h:2*z[h]-v for h,v in u.items()}
            test=gaps(u)
            for k in ('ln_B0','ln_AB_A','ln_mixed'):r[name+'_'+k]=test[k]-r[k]
        r.update(worst_grid=max(abs(x) for x in floats(rows,'quad_diff')),
            min_ess=min(floats(rows,'ess')),maxweight=max(floats(rows,'maxw')),
            peak_change=max(floats(rows,'max_change')),mean_change=max(floats(rows,'main_change')),
            root_error=max(floats(rows,'error')),steps=min(floats(rows,'steps')))
        for j in range(4):
            s=[idx[j,i] for i in range(2)];one=dict(**tag,model=j)
            join(one,s,'ess maxw first_gt1 second_gt1 first_larger first_mean second_mean')
            join(one,s,'P_focus P_year Pb16 Pb50 Pb84 ms16 ms50 ms84 alphaB16 alphaB50 alphaB84 Pa50 ma50 alphaA50 mb50',[median],[''])
            pars.append(one)
        results.append(r)
    summary('cd_smoothing',results);summary('cd_smooth_parameters',pars)
def sky():
    out=[]
    raw=stack('spectral/attrib_*_*_[0-9]*.csv')
    for (input_,law,model),sub in sorted(group(raw,'input law model').items()):
        by={(r['case'],r['mask'],int(r['rep'])):r for r in sub}
        assert len(by)==len(sub)
        for c in sorted(set(r['case'] for r in sub)|{'mixture10'}):
            w=mix(.1) if c=='mixture10' else {c:1.}
            masks=['linked','no_images','no_scans','no_sky']
            if not all((t,m,i) in by for t in w for m in masks for i in (0,1)):continue
            rec=dict(input=input_,law=law,model=model,case=c)
            def aux(ms):
                info=[]
                def Z(m,i):
                    z=[float(by[t,m,i]['corrected'])+log(v) for t,v in w.items()]
                    val=lse(z)
                    for t,e in zip(w,z):
                        if e>val-9.21:info.append(by[t,m,i])
                    return val
                return {m:[Z(m,i) for i in (0,1)] for m in ms},info
            A,info=aux(masks)
            def parts(x):
                s=x['linked']-x['no_sky']
                scans=(s+x['no_images']-x['no_scans'])*.5
                images=s-scans
                return dict(ln_sky=s,ln_abs=scans,ln_rel=images,ln_abs_last=x['linked']-x['no_scans'],
                    ln_rel_last=x['linked']-x['no_images'],BF_sky=exp(s))
            rec.update(parts({m:logavg(a) for m,a in A.items()}))
            join(rec,[parts({m:a[i] for m,a in A.items()}) for i in [0,1]],'ln_sky ln_abs ln_rel',[min,max],['min','max'])
            rec.update(miness=min(floats(info,'ess')),maxwt=max(floats(info,'maxweight')),minoverlap=min(floats(info,'overlap')))
            rec['reliable']=int(rec['miness']>150 and rec['maxwt']<.03 and rec['ln_sky_max']-rec['ln_sky_min']<.35)
            B,info=aux(['move_A'])
            rec.update(moveA_ess_min=min(floats(info,'ess')),moveA_maxwt=max(floats(info,'maxweight')))
            if rec['moveA_ess_min']>150 and rec['moveA_maxwt']<.03:
                rec['ln_linked_over_moveA']=logavg(A['linked'])-logavg(B['move_A'])
            out.append(rec)
    summary('cd_sky',out)
def exchange():
    out=[];track=[]
    for step in [1,2,4]:
        raw=stack('spectral/transfer%d_two_*_*_[0-9]*.csv'%step)
        for key,g in sorted(group(raw,'input law case model').items()):
            if len(g)<16//step:continue
            assert len(g)==16//step
            rec=dict(zip('input law case model'.split(),key),step=step)
            pair=[]
            for (i,),r in sorted(group(g,'rep').items()):
                r=sorted(r,key=lambda z:float(z['lo']))
                assert len(r)==8//step and float(r[-1]['hi'])==1.
                x=dict(ln_exchange=-sum(floats(r,'d_bar')),nested=-sum(floats(r,'d_nested')))
                for k in ['P_focus','ms50','alphaB50','Pb50','Kb50','ma50','Pa50','alphaA50']:x[k]=float(r[-1][k])
                pair.append(x)
            for (hi,),s in sorted(group(g,'hi').items()):
                row=dict(**rec,fraction=hi)
                join(row,s,'lnZ d_bar d_nested overlap P_focus ms50 Pb50 Kb50 alphaB50 ciB50 ma50')
                track.append(row)
            join(rec,pair,'ln_exchange nested P_focus ms50 alphaB50 Pb50 Kb50 ma50 Pa50 alphaA50')
            join(rec,g,'ess ess_left ess_right overlap',[min],['min'])
            rec.update(reliable=int(min(rec['ess_left_min'],rec['ess_right_min'])>=150 and rec['overlap_min']>.03
                 and rec['ln_exchange_hi']-rec['ln_exchange_lo']<.5))
            out.append(rec)
    summary('cd_exchange',out);summary('cd_exchange_steps',track)
if __name__=='__main__':scatter();sky();exchange()
