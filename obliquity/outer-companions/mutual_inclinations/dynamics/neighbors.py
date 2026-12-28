"""Small-cone resolved-source screen. These are plausible comovers only."""
from physics import *
from scipy.stats import fisher_exact, mannwhitneyu
from collections import defaultdict

def offset(p,q):
    a,b=np.deg2rad([float(p['ra']),float(p['dec'])])
    v,w=np.deg2rad([float(q['ra']),float(q['dec'])])
    x=np.cos(w)*np.sin(v-a)
    y=np.sin(w)*np.cos(b)-np.cos(w)*np.sin(b)*np.cos(v-a)
    z=np.sin(b)*np.sin(w)+np.cos(b)*np.cos(w)*np.cos(v-a)
    return np.hypot(x,y)/z*206264.806,np.array([x,y])/np.hypot(x,y)

def run():
    A=by(HERE/'host_limits.csv'); G=by(EPOCH/'gaia_hosts.csv')
    C=by(HERE/'curvature.csv')
    ns={}
    for f in HERE.glob('neighbor_*.csv'):
        u=by(f,'source_id');assert 0<len(u)<10000
        for h in set(ns)&set(u):assert ns[h]==u[h]
        ns.update(u)
    print('sources',len(ns),'missing',[h for h,r in A.items() if r['source_id'] not in ns],flush=True)
    assert all(r['source_id'] in ns for r in A.values())
    pairs=[]; stats=[];hosts=[]
    for h,r in A.items():
        g=G[h];s=ns[r['source_id']];d=float(g['dist_pc']);alpha=float(C[h]['alpha_perp'])
        use_catalog=(s['pmra']!='' and s['parallax']!='')
        pl=num(s['parallax']) if use_catalog else num(g['fit_plx'])
        sp=num(s['parallax_error']) if use_catalog else .15
        pm=np.array([num(s[k]) if use_catalog else num(g[k]) for k in ['pmra','pmdec']])
        smu=np.hypot(num(s['pmra_error']),num(s['pmdec_error'])) if use_catalog else .3
        motion=np.array([num(g[k]) for k in ['pmra','pmdec']])
        normal=np.array([-motion[1],motion[0]])/np.linalg.norm(motion)
        assert pl>0 and np.isfinite(sp+smu+pm.sum())
        n=0;blend=0;match=[];loose=[]
        for sid,u in ns.items():
            if sid==s['source_id']:continue
            if abs(float(u['dec'])-float(s['dec']))>.034:continue
            theta,unit=offset(s,u)
            if theta<0 or theta>min(120.,max(8.,2050./d))+.00002:continue
            n+=1
            sep=theta*d;mag=num(u['phot_g_mean_mag'])-float(g['G'])
            if theta<3. and (not np.isfinite(mag) or mag<6.):blend+=1
            pe=num(u['parallax_error']); px=num(u['parallax'])
            dpl=abs(px-pl)/np.sqrt(pe*pe+sp*sp+.04**2+(pl*min(sep,2000)/206265/d)**2)
            dp=np.linalg.norm(np.array([num(u[k])for k in ['pmra','pmdec']])-pm)
            err=np.sqrt(smu**2+num(u['pmra_error'])**2+num(u['pmdec_error'])**2+.1**2)
            # Conservative circular speed allowance converted to escape speed,
            # at projected separation with a companion of equal stellar mass.
            vmax=42.12*np.sqrt(2.*float(r['Msun'])/sep)
            mumax=1000*vmax/(4.74047*d)
            bright=theta<3. and (not np.isfinite(mag) or mag<6.)
            candidate=bool(sep<=2000 and px/pe>=5 and dpl<=4 and dp<mumax+3*err and num(u['ruwe'])<1.6)
            broad=bool(sep<=2000 and px/pe>=3 and dpl<=6 and dp<mumax+4*err)
            acc_eq=4.*np.pi**2*float(r['Msun'])*1000./d/sep**2
            ratio=abs(acc_eq*(unit@normal))/abs(alpha)
            if candidate:match.append((sep,ratio))
            if broad:loose.append(sep)
            if bright or broad or candidate:
                pairs.append(dict(host=h,host_id=s['source_id'],neighbor=sid,main_catalog_astrometry=int(use_catalog),
                    sep_arcsec=theta,s_at_host_AU=sep,delta_G=mag,neighbor_RUWE=num(u['ruwe']),close_bright=int(bright),
                    delta_plx_in_sigma=dpl,delta_pm_masyr=dp,allowance_masyr=mumax+3*err,neighbor_plx=px,
                    possible_comover=int(candidate),loose_match=int(broad),alpha_perp=alpha,
                    accel_perp_equal_mass=acc_eq*(unit@normal),frac_of_abs_curvature_if_equal_mass=ratio))
        hosts.append(dict(host=h,source_id=s['source_id'],abs_lambda=float(r['abs_lambda']),angle_high=int(r['high_angle']),
               Nstar=int(r['Nstar']),known_multi=int(r['Nstar'])>1,N_in_cone=n,query_radius_arcsec=min(120.,max(8.,2050./d)),
               close_bright=blend,n_comoving=len(match),n_loose=len(loose),near_AU=min([x[0] for x in match],default=np.nan),
               max_relative_accel=max([x[1] for x in match],default=np.nan),block_p=C[h]['block_p'],max_p=C[h]['max_p'],
               BH_q=C[h]['BH_q'],motion_flag=int(r['motion_flag'])))
    save('neighbors.csv',pairs);save('host_environment.csv',hosts)
    for label,filt in [('all',lambda r:True),('archive_single',lambda r:not r['known_multi']),
      ('archive_multiple',lambda r:r['known_multi']),('near_source',lambda r:r['close_bright']),
      ('comoving',lambda r:r['n_comoving']),('no_comoving',lambda r:not r['n_comoving']),
      ('isolated',lambda r:not(r['known_multi']or r['n_loose']or r['close_bright']))]:
        s=[r for r in hosts if filt(r)]
        hi=[r for r in s if r['angle_high']];lo=[r for r in s if not r['angle_high']]
        if not len(hi)*len(lo):continue
        for metric,rule in [('block_p',.05),('max_p',.05),('BH_q',.05),('motion_flag',1),
                    ('n_comoving',1),('close_bright',1),('n_loose',1)]:
            vals=lambda x:np.array([float(r[metric]) for r in x])
            large,small=vals(hi),vals(lo)
            flag=lambda x: int(sum(x<=rule)if rule<1 else sum(x>=1))
            a,b=flag(large),flag(small)
            p=fisher_exact([[a,len(hi)-a],[b,len(lo)-b]])[1]
            if label!='all' and metric in ['n_comoving','close_bright','n_loose']:continue
            stats.append(dict(subset=label,metric=metric,Nhigh=len(hi),flag_high=a,Nlow=len(lo),flag_low=b,
                  Fisher=p,continuous_rank_p=mannwhitneyu(large,small,alternative='two-sided')[1]if rule<1 else np.nan))
            print(label,metric,a,len(hi),b,len(lo),round(p,4))
    save('environment.csv',stats)
if __name__=='__main__':run()
