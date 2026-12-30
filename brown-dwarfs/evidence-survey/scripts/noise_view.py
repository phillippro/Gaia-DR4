"""Summarize continuous simultaneous noise fits on both components of CD−35.

All six proposed noise coordinates are integrated at once in the grouped
fits. Diagnostic partial likelihoods (e.g. no sky term on B) leave all the
observations and the spectroscopic ephemeris in place. These ratios are
not competing formation channels. The physical comparisons are M2/M0 and
M3/M1, together with a mix of equal prior chances of an A planet.
"""
from two_summary import *
def run():
    raw=stack('spectral/skyfit_*_*_*_*_*_0.csv')
    pars=[];out=[];ctrl=[]
    for key,g in sorted(group(raw,'input law mode').items()):
        a=dict(zip('input law mode'.split(),key))
        e=group(g,'rep')
        Z={};means={}
        for (i,),r in e.items():
            assert len(set(q['model'] for q in r))==len(r)
            if len(r)==4:Z[i]={int(q['model']):float(q['logz']) for q in r}
        if len(Z)<2:continue
        for j in range(4):
            h=[r for r in g if int(r['model'])==j and r['rep'] in Z]
            m=means[j]=logavg([z[j] for z in Z.values()])
            b=dict(**a,model=j,n=len(h),lnZ=m,nscan=h[0]['nscan'])
            join(b,h,'logz error ess sig1_gt1 sig2_gt1 sig1_larger focus')
            labels='mb mtot aw ew plx floorA floorB corrA corrB sigma1 sigma2 Ja Jb'.split()
            if j>=2:labels+='ms Pb Kb eb alphaB ciB frac'.split()
            if j%2:labels+='ma Pa Ka alphaA'.split()
            if 'gpAmp50' in h[0]:labels+='gpAmp gpWidth gpCycles'.split()
            for k in labels:
                for p in ['05','16','50','84','95']:
                    b[k+p]=median(floats(h,k+p))
                b[k+'_spread']=max(floats(h,k+'50'))-min(floats(h,k+'50'))
            pars.append(b)
            if j>=2:
                c=dict(**a,model=j,n=len(h))
                u=[]
                for r in h:
                    d=-float(r['off_sky'])
                    s=.5*(d+float(r['off_image'])-float(r['off_scan']))
                    u.append(dict(ln_sky=d,ln_abs=s,ln_rel=d-s))
                join(c,u,'ln_sky ln_abs ln_rel')
                c['miness']=min(min(floats(h,k+'_ess')) for k in ('off_scan','off_sky','off_image'))
                c['maxweight']=max(max(floats(h,k+'_peak')) for k in ('off_scan','off_sky','off_image'))
                c['BF_sky']=exp(c['ln_sky_mid'])
                c['resolved']=int(c['miness']>=200 and c['maxweight']<.03 and c['ln_sky_hi']-c['ln_sky_lo']<.35)
                ctrl.append(c)
        t=dict(**a,n=len(Z),nscan=g[0]['nscan'],**gaps(means))
        t.update({'Z'+str(j):v for j,v in means.items()})
        z=[gaps(d) for d in Z.values()]
        join(t,z,'ln_A0 ln_B0 ln_AB_A ln_BA ln_mixed')
        t.update(repeat_span=t['ln_mixed_hi']-t['ln_mixed_lo'],
           max_single_error=max(floats(g,'error')),miness=min(floats(g,'ess')))
        out.append(t)
    summary('cd_noise',out);summary('cd_noise_parameters',pars);summary('cd_noise_channels',ctrl)
    out=[]
    for k,g in sorted(group(stack('spectral/skypath*csv'),'input law mode model step').items()):
        e=group(g,'rep');rec=dict(zip('input law mode model step'.split(),k))
        if len(e)<2:continue
        sub=[]
        for (i,),r in sorted(e.items()):
            assert len(r)==8//int(k[-1])
            sub.append(dict(ln_swap=sum(floats(r,'swap_cost')),nested=sum(floats(r,'nested'))))
        join(rec,sub,'ln_swap nested')
        join(rec,g,'ess_left ess_right overlap',[min],['min'])
        rec['resolved']=int(min(rec['ess_left_min'],rec['ess_right_min'])>=150 and rec['overlap_min']>.03 and
                         rec['ln_swap_hi']-rec['ln_swap_lo']<.5)
        out.append(rec)
    summary('cd_noise_swap',out)
if __name__=='__main__':run()
