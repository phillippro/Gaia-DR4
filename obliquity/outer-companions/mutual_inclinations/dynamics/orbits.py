"""Published companion and Gaia-only trial orbits, analyzed separately."""
from physics import *
from scipy.special import expit,logit
from scipy.stats import spearmanr
from collections import defaultdict
def metrics(s,m,po,e,cap):
    c=core(s,m,po,e)
    g,B,C,q,pc,gr=c
    # m / b^3 in Mj / au^3. g is the precession coefficient in cycles per day.
    tide=m/((s[0]+m*JUP)*(po/365.25)**2*(1-e**2)**1.5)
    return dict(mass_mj=m,tidal_field=tide,g_per_myr=g*365.25e6,Pcrit_day=pc,
                eps_cap=eps(c,cap),eps25=eps(c,25.),GR_over_g=gr)
def details(s,m,po,e,cap,t,l):
    d=metrics(s,m,po,e,cap)
    p=spin(t)
    d.update(eps_reported=eps(core(s,m,po,e),p),
             Pcrit_low_kq=core(s,m,po,e,kq=.003)[4],
             Pcrit_high_kq=core(s,m,po,e,kq=.02)[4])
    return dict(host=t['hostname'],inner=t['pl_name'],abs_lambda=l,
          Pouter_day=po,ecc_outer=e,**attributes(t),**d)
def logdraw(r,k,z):
    m=float(r[k]); a=float(r[k+'_minus']); b=float(r[k+'_plus'])
    if k=='e':
        q=logit(m);return expit(half(z,q-logit(max(m-a,1.e-6)),q,logit(min(m+b,1.-1.e-6))-q))
    return np.exp(half(z,np.log(m/(m-a)),np.log(m),np.log((m+b)/m)))
def store_draws(draws,rng,r,t,m,P,e):
    lam=abs(wrap(half(rng.standard_normal(len(m))/Z84,float(r['lambda_lo']),float(r['lambda_deg']),float(r['lambda_hi']))))
    draws[r['host']]=dict(abs_lambda=lam,**metrics(star(t),m,P,e,pmax(t)))
def rank(sample,rows,draws):
    out=[]
    for metric in ['mass_mj','tidal_field','g_per_myr','Pcrit_day','eps25','eps_cap']:
        subset=[z for z in rows if np.isfinite(z[metric])]
        x=np.array([z['abs_lambda'] for z in subset],float)
        y=np.array([z[metric] for z in subset])
        names=[z['host']for z in subset]
        rho=spearmanr(x,y)[0]
        fixed=test(x,y)
        assert abs(rho-fixed['rho'])<1.e-9
        leave=np.array([spearmanr(np.delete(x,k),np.delete(y,k))[0]for k in range(len(x))])
        a,b=[np.column_stack([draws[h][key]for h in names]) for key in ['abs_lambda',metric]]
        dr=lorho(a,b)
        for i in (0,10,95):
            assert abs(dr[i]-spearmanr(a[i],b[i])[0])<1.e-8
        out.append(dict(sample=sample,metric=metric,**fixed,leave_min=leave.min(),leave_max=leave.max(),
                        ndraw=len(dr),**summarize(dr)))
    return out
def main():
    T,N,S=readstars()
    rng=np.random.default_rng(2026122810)
    B=by(PARENT/'results/published_joint_fits.csv')
    J=by(RESULT/'joint_pairs.csv');missing=by(RESULT/'missing_angles.csv')
    Ga=by(RESULT/'gaia_only_profiles.csv')
    joint=[]; gaia=[]; results=[]; pubdraw={}; gdraw={}; alt=[]
    for h,r in B.items():
        q=J.get(h,missing.get(h));t=T[q['inner']]; s=star(t)
        assert h==t['hostname'] and t['pl_bmassjlim']=='0'
        m,po,e=[float(r[k])for k in ('M_Mj','P_d','e')]
        a=details(s,m,po,e,pmax(t),t,float(q['abs_lambda'])if h in J else np.nan)
        row=dict(outer=r['outer'],median_under13=int(m<13),min_tilt=float(r['min_tilt_deg']),**a)
        # Approximate independent published marginal quantiles. No attempt to
        # reconstruct an author's joint likelihood.
        mm,pp,ee=[logdraw(r,k,rng.standard_normal(32000)/Z84)for k in ('M_Mj','P_d','e')]
        if h in J:store_draws(pubdraw,rng,q,t,mm,pp,ee)
        for k,v in metrics(s,mm,pp,ee,pmax(t)).items():
            row.update({k+'_'+j:x for j,x in zip(['16','50','84'],np.quantile(v,[.16,.50,.84]))})
        joint.append(row)
        print(h,'Pcrit, Pmax, eps_max, eps_rot',*(round(a[x],3)for x in ['Pcrit_day','Pmax_day','eps_cap','eps_reported']),flush=True)
    obs=[r for r in joint if r['host'] in J]; low=[r for r in obs if r['median_under13']]
    for name,z in [('planet9',low),('all12',obs),('giant7',[r for r in low if not int(J[r['host']]['benchmark'])])]:
        results+=rank(name,z,pubdraw)
    save('joint.csv',joint)
    # Test an alternative, internally consistent catalogue row at WASP-8.
    for u in read(PARENT/'inputs/ps.csv'):
        if u['pl_name']!='WASP-8 b' or not all(u[k] for k in ['st_mass','st_rad','pl_bmassj']): continue
        s=star(u);t=T['WASP-8 b'];m,po,e=[float(B['WASP-8'][k]) for k in ('M_Mj','P_d','e')]
        for kq in [.003,.01,.02]:
            c=core(s,m,po,e,kq=kq);cap=V0*s[1]/central(t,'st_vsin')
            alt.append(dict(reference=html.unescape(re.sub('<.*?>','',u['pl_refname'])).strip(),M=s[0],R=s[1],m=s[2],
                       kq=kq,Pcrit=c[4],Pmax=cap,eps_cap=eps(c,cap),eps_at_7p785=eps(c,7.785)))
    save('wasp8.csv',alt)
    # Draw one point per star. Preserve mass, period and eccentricity covariance.
    for h,g in by(RESULT/'astro_orbits.csv').items():
        q=Ga[h];t=T[q['inner']];s=star(t)
        assert h==t['hostname']
        chunks=[]
        for k in [0,1]:
            with np.load(RESULT/'draws'/(h.replace(' ','_')+'_refined_'+str(k)+'.npz')) as part:
                assert str(part['source_id'])==N[h]['source_id']
                chunks.append(part['chain'].copy())
        chain=np.vstack(chunks);rng.shuffle(chain); P,e,_,m=chain.T[:4]
        assert abs(np.median(m)-float(g['mass50']))<1.e-7 and abs(np.median(P)-float(g['P50']))<1.e-7
        store_draws(gdraw,rng,q,t,m,P*365.25,e)
        row=dict(host=h,inner=t['pl_name'],abs_lambda=float(q['abs_lambda']),status=g['status'],**attributes(t),
                 inner_mass_limit=t['pl_bmassjlim'],mass_under13=float(g['frac_mass_below13']))
        for key,v in gdraw[h].items():
            if key=='abs_lambda':continue
            a,b,c=np.quantile(v,[.16,.50,.84]);row.update({key+'_16':a,key:b,key+'_84':c})
        u=gdraw[h]['eps_cap']
        filt=(m<13)
        row['fraction_cap_ge1']=np.mean(u>=1) if np.isfinite(u).all() else np.nan
        row['fraction_m_under13_and_cap_ge1']=np.mean(filt&(u>=1)) if np.isfinite(u).all() else np.nan
        gaia.append(row)
    save('gaia.csv',gaia)
    results+=rank('Gaia16',gaia,gdraw)
    results+=rank('Gaia_no_overlap',[z for z in gaia if z['host'] not in J],gdraw)
    save('ranks.csv',results)
    for z in results:
        if z['sample'] not in ['giant7','Gaia_no_overlap']:
            print(z['sample'],z['metric'],z['n'],*(round(z[k],3) for k in ['rho','p_two_sided','q025','q50','q975']))
if __name__=='__main__':main()
