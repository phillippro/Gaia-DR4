"""Within-extraction comparisons for CD-35 2722 B.

The noise families overlap, so averaging all available rows blindly
would give undue weight to the annual sub-models. Report the matched
comparison for each, with an explicit equal-weight sensitivity set.
Only one measurement of each observing night belongs to any fit.
"""
from robust_summary import *
def main():
    tags=('broad','red','earth','annualGP','quasi','annred','annual')
    priors=[tags,('broad','annual'),('red','earth','annualGP','quasi','annred'),('earth','annualGP','annual')]
    comp=[];mix=[];measure=[]
    runs=group(stack('spectral/skyfit_*_*_grouped_*_*_0.csv'),'input law rep')
    param={(r['input'],r['law'],r['mode'],r['model']):r for r in read('results/cd_noise_parameters.csv')}
    for (v,m),t in group(read('results/cd_noise.csv'),'input mode').items():
        if m!='grouped':continue
        h={r['law']:r for r in t}
        if 'broad' not in h:continue
        lines={}
        for k,q in h.items():
            if k in ('astro','astfocus'):continue
            z=[float(q['Z%d'%i]) for i in range(4)]
            a,b=[lse(s)-log(2.) for s in (z[:2],z[2:])]
            assert abs(b-a-float(q['ln_mixed']))<2.e-6
            lines[k]=[a,b]
        for k,(a,b) in lines.items():
            r=h[k];a0,b0=lines['broad']
            u=dict(data=v,law=k,n=r['n'],base=a,with_orbit=b,lnB=b-a,BF=exp(b-a),repeat_lo=r['ln_mixed_lo'],
                  repeat_hi=r['ln_mixed_hi'],span=r['repeat_span'],miness=r['miness'],A0=r['ln_A0'],B0=r['ln_B0'],
                  AB_A=r['ln_AB_A'],null_vs_white=a-a0,orbit_vs_white=b-b0,white_orbit_vs_null=b0-a,
                  probability_A_if_B=exp(float(r['Z3'])-b)*.5,probability_A_if_noB=exp(float(r['Z1'])-a)*.5)
            for j in [0,2,3]:
                x=param[v,k,m,str(j)]
                for col in ['gpAmp50','gpWidth50','gpCycles50','Jb50','alphaB50','ciB50','Kb50','eb50','Pb16','Pb50','Pb84','ms16','ms50','ms84','focus_mid']:
                    if x.get(col):u['M%d_'%j+col]=x[col]
            comp.append(u)
            measure.append({g:u[g] for g in ('data','law','lnB','span','miness','B0','AB_A','M2_Pb16','M2_Pb50','M2_Pb84','M2_ms16','M2_ms50','M2_ms84','M2_Kb50','M2_alphaB50','M2_focus_mid')})
        for pp in priors:
            if set(pp)-lines.keys():continue
            for priorA in [.0,.5,1.]:
                weights=[1.-priorA,priorA]
                def mixed(k,r=None):
                    if r is None:q=h[k];z=[float(q['Z'+str(j)]) for j in range(4)]
                    else:
                        rr=runs[v,k,str(r)]
                        assert len(rr)==4
                        z=[float(next(u['logz'] for u in rr if int(u['model'])==j)) for j in range(4)]
                    return [lse([log(w)+z[2*i+j] for j,w in enumerate(weights) if w]) for i in (0,1)]
                def combine(rep):
                    z={k:mixed(k,rep) for k in pp}
                    totals=[lse([a[j] for a in z.values()]) for j in (0,1)]
                    return totals[1]-totals[0],z,totals
                f,z,totals=combine(None)
                sub=[combine(j)[0] for j in range(min(int(h[k]['n']) for k in pp))]
                u=dict(data=v,controls='+'.join(pp),n=len(pp),priorA=priorA,lnB=f,BF=exp(f),lo=min(sub),hi=max(sub))
                for j in range(2):
                    for k in pp:u['w%d_'%j+k]=exp(z[k][j]-totals[j])
                mix.append(u)
    summary('cd_covariance',comp);summary('cd_signal',measure);summary('cd_average',mix)
if __name__=='__main__':main()
