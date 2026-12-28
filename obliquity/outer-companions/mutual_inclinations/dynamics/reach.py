"""Coupling and flagging for hypothetical companions using the replayed searches."""
from physics import *
from collections import defaultdict

def summarize_trials(u,mask,hit,rec):
    ok=mask & np.isfinite(u)
    rate=lambda b:float(np.mean(b[ok])) if ok.any() else np.nan
    subset=ok&(u>=1)
    return dict(N_trial=int(ok.sum()),frac_flag=rate(hit),frac_eps_ge1=rate(u>=1),
      frac_flag_and_eps_ge1=rate((u>=1)&hit),n_eps_ge1=int(subset.sum()),
      conditional_flag=hit[subset].mean() if subset.any() else np.nan,
      conditional_period=rec[subset].mean() if subset.any() else np.nan,
      frac_eps_lt01=rate(u<.1))

def main():
    T,N,S=readstars()
    inner=defaultdict(list)
    for a in read(HERE/'multiples.csv'):
        inner[a['hostname']].append((a['pl_name'],float(a['pl_orbper'] or 0)))
    data=np.load(HERE/'paired.npz')
    allrows=[];summary=[]; trials=defaultdict(list)
    period=data['period']; ecc=data['ecc']; ms=data['mass'][:,None]
    hit=data['hit']; rec=data['recovery']
    keep=data['valid'][:,None,:] & (ms<=10)&(period[:,None,:]>=2**.5)&(period[:,None,:]<2**2.5)
    for l,h in enumerate(data['host']):
        r=N[h];sel=S[h];t=T[r['planet']];s=star(t)
        assert int(sel['use']) and float(sel['lambda_deg'])==float(r['lambda_deg'])
        lam=abs(float(r['lambda_deg']));cap=pmax(t); p=spin(t)
        other=[a for a,per in inner[h] if a!=r['planet'] and per<max(5*s[-1],.6*365.25)]
        if int(r['Nplan'])>max(1,len(inner[h])):assert int(r['Nstar'])>1
        site=bool(t['pl_bmassprov']=='Mass' and t['pl_bmassjlim']=='0' and np.isfinite(cap))
        cool=float(r['teff'])<6250
        clean=site and int(r['Nstar'])==1 and not other
        mild=t['pl_orbeccenlim']=='0' and 0<=num(t['pl_orbeccen'])<=.2
        simple=clean and mild and cool
        hi=lam>30; flag=int(sel['outcome'])
        minP=max(2**.5*365.25,5*s[-1])
        peak=core(s,10.,minP,.7)
        per3=core(s,5.,3*365.25,.3)
        nominal=eps(peak,cap)
        baseline=eps(per3,cap) if 3*365.25>=5*s[-1] else np.nan
        pc3=per3[4] if 3*365.25>=5*s[-1] else np.nan
        # An upper envelope over the box. Outer strength decreases with
        # period and increases with e and m for positive differential torque.
        possible=core(s,ms,period[l]*365.25,ecc[l])
        z=eps(possible,cap)
        assert not np.isfinite(nominal) or max(z[keep[l]])<=nominal+1.e-8
        for name,u in [('vsini_ceiling',z),('reported_spin',eps(possible,p)),
                       ('10_day',eps(possible,10)),('25_day',eps(possible,25))]:
            trials[name].append(u)
        # Stress test that decreases stellar quadrupole, inner mass, R and v sin i.
        # Perturb to one reported asymmetric error. A missing error holds the value fixed.
        def edge(k,up):
            b=float(t[k]); delta=abs(float(t[k+('err1' if up else 'err2')] or 0))
            return b+delta if up else b-delta
        stress=np.nan
        if site:
            mv=edge('pl_bmassj',False); rv=edge('st_rad',False); vv=edge('st_vsin',False)
            if mv>0 and vv>0 and rv>0:
                # Avoid assuming monotonicity in stellar mass by checking both endpoints.
                stress=max(eps(core([M,rv,mv,s[-1]],10.,minP,.7,kq=.003),V0*rv/vv)
                    for M in [edge('st_mass',False),s[0],edge('st_mass',True)] if M>0)
        part=summarize_trials(z,keep[l],hit[l],rec[l])
        allrows.append(dict(host=h,source_id=r['source_id'],planet=r['planet'],abs_lambda=lam,
            high_angle=int(hi),lambda_error=float(r['err_deg']),motion_flag=flag,
            Teff_K=r['teff'],Nstar=r['Nstar'],other_close=' | '.join(other),
            inner_mass_source=t['pl_bmassprov'],mass_limit=t['pl_bmassjlim'],**attributes(t),
            direct_mass_and_vsini=int(site),single_no_known_close_planet=int(clean),
            simple_cool_low_e=int(simple),Pcrit_5Mj_3yr_e03_day=pc3,
            eps_5Mj_3yr_e03_cap=baseline,Pout_min_window_day=minP,
            Pcrit_10Mj_minP_e07_day=peak[4],eps_cap=nominal,
            eps_cap_kq003=eps(core(s,10.,minP,.7,kq=.003),cap),eps_cap_stress=stress,
            eps_max_reported_spin=eps(peak,p),**part))
    save('host_limits.csv',allrows)
    v=lambda k:np.array([float(r[k])for r in allrows])
    large=v('high_angle').astype(bool)
    for label,ok in [('projected_speed',np.isfinite(v('Pmax_day'))),('direct_mass',v('direct_mass_and_vsini')>0),
            ('no_known_nearby_or_stellar',v('single_no_known_close_planet')>0),
            ('cool_mild_single',v('simple_cool_low_e')>0),
            ('direct_mass_hot', (v('direct_mass_and_vsini')>0)&(v('Teff_K')>=6250)),
            ('direct_mass_cool',(v('direct_mass_and_vsini')>0)&(v('Teff_K')<6250))]:
        for value in [True,False]:
            sel=ok & (large==value)
            for x in ['eps_5Mj_3yr_e03_cap','eps_cap','eps_cap_kq003','eps_cap_stress','eps_max_reported_spin']:
                good=sel&np.isfinite(v(x)); ss=v(x)[good]
                summary.append(dict(sample=label,angle='high' if value else 'low',scenario=x,N=int(good.sum()),
                  eps_lt01=int(sum(ss<.1)),eps_lt03=int(sum(ss<.3)),eps_lt1=int(sum(ss<1)),eps_ge1=int(sum(ss>=1)),
                  n_motion=int(sum(v('motion_flag')[good])),n_motion_eps_ge1=int(sum(v('motion_flag')[good&(v(x)>=1)]))))
    save('reach.csv',summary)
    outcome=[]
    for name in trials:
        u=np.array(trials[name])
        for label,ok in [('direct_mass',v('direct_mass_and_vsini')>0),
             ('cool_mild_single',v('simple_cool_low_e')>0)]:
            for g,which in [('high',large),('low',~large)]:
                for m in [0.,1.,3.,5.,10.]:
                    mask=keep & (which&ok)[:,None,None] & ((ms==m) if m else True)
                    sel=(np.isfinite(u)&mask).any(axis=(1,2))
                    tr=summarize_trials(u,mask,hit,rec)
                    reach=(mask&(u>=1)).any(axis=(1,2))
                    outcome.append(dict(sample=label,angle=g,spin=name,mass_mj=m if m else 'pooled',
                            n_hosts=int(sel.sum()),hosts_any_eps_ge1=int(reach.sum()),**tr))
    save('recovery.csv',outcome)
    for a in summary:
        if a['sample']=='direct_mass' and a['angle']=='high':print(a)
    for a in outcome:
        if a['sample']=='direct_mass' and a['angle']=='high' and a['mass_mj']=='pooled':print(a)
    print('Weak even under the sensitivity test')
    for a in sorted(allrows,key=lambda r:r['eps_cap_stress'] if np.isfinite(r['eps_cap_stress']) else 1.e50):
        if a['high_angle'] and a['eps_cap_stress']<1:
            print(a['host'],a['abs_lambda'],a['Teff_K'],a['Pmax_day'],a['eps_cap'],a['eps_cap_stress'])
if __name__=='__main__':main()
