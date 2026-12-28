"""How sensitive are the angle tests to mass membership and plotted values?"""
from common import *
from ranks import sim,summarize,Z84,lorho
from figures_check import exact_test
from scipy.stats import rankdata
from itertools import product,permutations
from scipy.special import ndtri,ndtr
def subset_rho(x,y,valid):
    def ranks(z):return valid*np.argsort(np.argsort(np.where(valid,z,np.inf),axis=1),axis=1)
    n=valid.sum(axis=1)
    rr=ranks(x)-ranks(y)
    ok=n>=4
    vals=(1-6*(rr**2).sum(1)[ok]/(n[ok]*(n[ok]**2-1)))
    return dict(n16=np.quantile(n,.16),n50=np.median(n),n84=np.quantile(n,.84),retained=ok.mean(),**summarize(vals))
def mass():
    rng=np.random.default_rng(928413)
    rs=build_joint();n=40000
    x,y,t=sim(rs,rng,n)
    # Illustrate unknown covariance with a Gaussian copula for mass and
    # the MINIMUM tilt. A range of positive and negative correlations
    # is tested rather than claiming independent mass/tilt posteriors.
    fy=(rankdata(y,axis=0)-.5)/n
    zz=ndtri(fy)
    z=rng.normal(size=zz.shape)
    m=col(rs,'outer_mass_mj')
    lm=np.log(m)
    p=lm-np.log(m-col(rs,'mass_lo'))
    q=np.log(m+col(rs,'mass_hi'))-lm
    rows=[]
    for dep in [-.8,0,.5,.8]:
        latent=dep*zz+np.sqrt(1-dep**2)*z
        M=np.exp(half(latent/Z84,p,lm,q))
        for cut in [10.,13.,15.,20.]:
            row=dict(cut=cut,copula=dep,**subset_rho(x,y,M<cut))
            if cut==13.:print('membership',dep,*(round(row[k],3)for k in ['n50','q025','q50','q975']),flush=True)
            rows.append(row)
    write('mass_membership.csv',rows)
def extended():
    a=read(R/'extended_pairs.csv')
    fixed=[r for r in a if r['mass_class']!='unclassified']
    extra=[r for r in a if r not in fixed]
    ranges=by(R/'published_plot_check.csv')
    bounds=np.array([[float(ranges[r['host']][k]) for k in ['bar_left_deg','bar_right_deg']]for r in extra])
    rows=[]
    for case,ss in [('all',fixed),('remove_3_heavy',[r for r in fixed if r['mass_class']=='below13'])]:
        y=col(ss,'tilt_min');x=col(ss+extra,'abs_lambda')
        ye=np.sort(y)
        # Enumerate strictly ordered placements within the plotted bars.
        # Each of the new angles can fall in any open gap between existing ranks.
        gaps=np.r_[0,ye,90.]
        for slots in product(range(len(ye)+1),repeat=3):
            for order in permutations(range(3)):
                if any(slots[i]>slots[j]for i,j in zip(order,order[1:])):continue
                new=np.zeros(3);minimum=0.
                for j in order:
                    v=max(minimum,gaps[slots[j]],bounds[j,0])+1.e-6
                    if v>=min(gaps[slots[j]+1],bounds[j,1]):break
                    new[j]=v;minimum=v
                else:
                    z=np.r_[y,new]
                    ranks=rankdata(z)[-3:]
                    rows.append(dict(scope=case,**{r['host']+'_rank':int(u) for r,u in zip(extra,ranks)},**exact_test(x,z)))
        vals=[r for r in rows if r['scope']==case]
        assert len(vals)==len({tuple(r[v['host']+'_rank']for v in extra)for r in vals})
        print('Rank placements within bars',case,len(vals),[(k,min(col(vals,k)),max(col(vals,k))) for k in ['rho','p_exact']],flush=True)
    write('extension_orders.csv',rows)
def psi():
    # For the epoch sample, keep TEPCat's preferred psi when available.
    # HAT-P-11 and HAT-P-7 each have competing 3D measurements and
    # a preferred projected angle only. Choose explicit substitutes for them.
    rr=[r for r in build_gaia() if r['was_primary']]
    special={'HAT-P-11':'2023A+A...669A..63B','HAT-P-7':'2014PASJ...66...94B'}
    all_meas=list(csv.reader(open('../inputs/tepcat.csv')))[3:]
    use=[];selected=[]
    for r in rr:
        h=r['host']
        match=[v for v in read(C/'angle_measurements.csv') if v['host']==h and v['catalogue']=='TEPCat mirror' and v['reference']==r['angle_reference']]
        assert len(match)==1
        for v in all_meas:
            if v[0]!=match[0]['object'] or v[8]=='-999' or not 0<=float(v[8])<=180:continue
            match_ref=special.get(h,r['angle_reference'])
            el=dict(host=h,inner=r['inner'],preferred=int(v[4]=='y'),selected=int(v[12]==match_ref),psi=float(v[8]),
                    psi_lo=float(v[10]),psi_hi=float(v[9]),ref=v[12],reference=v[11])
            use.append(el)
            if el['selected']:selected.append(el)
    print('3D stellar estimates in motion sample',[r['host'] for r in selected],flush=True)
    assert len(selected)==len({r['host']for r in selected})==6
    write('astro_psi_sources.csv',use)
if __name__=='__main__':psi();mass();extended()
