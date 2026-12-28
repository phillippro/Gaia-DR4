"""Node-dependent pole speed and circular-equivalent transit chord response.
The unknown sky node is drawn independently of obliquity for the comparison.
"""
from orbits import *
def maximum(a,b):
    # Maximum of b |a+b cos D| |sin D| over node difference D.
    root=np.hypot(a,np.sqrt(8)*b)
    x=np.divide(2*b,root+abs(a),out=np.zeros_like(b),where=(root+abs(a))>0)
    return b*(abs(a)+b*x)*np.sqrt(np.maximum(0.,1.-x*x))
def zstat(i,ci):
    return np.cos(i)*ci,np.sin(i)*np.sqrt(np.maximum(0.,1-ci**2))
def main():
    rng=np.random.default_rng(691227)
    T,G,_=readstars();out=[];ranks=[]
    J=by(RESULT/'joint_pairs.csv');Ga=by(RESULT/'gaia_only_profiles.csv')
    Pub=by(PARENT/'results/published_joint_fits.csv')
    I=by(RESULT.parent/'raw/transit.csv','pl_name')
    N=by(PARENT/'epoch_study/raw/nea.csv','pl_name')
    missing={}
    for h,r in by(RESULT/'missing_angles.csv').items():
        point=I[r['inner']];u=Pub[h]
        missing[h]=dict(inner=r['inner'],abs_lambda='',in_i=point['pl_orbincl'],in_hi=point['pl_orbinclerr1'],
            in_lo=abs(num(point['pl_orbinclerr2'])),out_i=u['i_deg'],out_hi=u['i_deg_plus'],out_lo=u['i_deg_minus'])
    for sample,rs in [('published',J),('astrometry', {h:Ga[h] for h in by(RESULT/'astro_orbits.csv')}),('no_obliquity',missing)]:
        draws=defaultdict(dict)
        for h,r in rs.items():
            t=T[r['inner']];s=star(t);M,R,m,pi=s
            aR=(M*(pi/365.25)**2)**(1./3.)/(RSUN*R)
            if sample!='astrometry':
                n=32000
                u=Pub[h]
                m2,p,e=[logdraw(u,k,rng.standard_normal(n)/Z84) for k in ('M_Mj','P_d','e')]
                inc=half(rng.standard_normal(n)/Z84,num(r['out_lo']),num(r['out_i']),num(r['out_hi']))
                co=np.cos(np.deg2rad(np.clip(inc,0.,180.)))
            else:
                trials=[]
                for j in [0,1]:
                    with np.load(RESULT/'draws'/(h.replace(' ','_')+'_refined_'+str(j)+'.npz')) as d:
                        assert str(d['source_id'])==G[h]['source_id'];trials.append(d['chain'].copy())
                trials=np.vstack(trials);rng.shuffle(trials)
                p,e,co,m2=trials.T[:4];p=p*365.25;n=len(p)
            if sample!='no_obliquity':lam=abs(wrap(half(rng.standard_normal(n)/Z84,num(r['lambda_lo']),num(r['lambda_deg']),num(r['lambda_hi']))))
            i=np.deg2rad(half(rng.standard_normal(n)/Z84,num(r['in_lo']),num(r['in_i']),num(r['in_hi'])))
            A,B=zstat(i,co)
            # Translate the characteristic scale to first-to-fourth contact
            # duration at fixed central circular geometry. No detectability claim.
            bc=abs(aR*np.cos(np.deg2rad(num(r['in_i']))))
            rc=1.+num(N[r['inner']]['pl_radj'])*71492./695700./R
            slope=np.nan
            if bc<rc<aR and 0.<=num(t['pl_orbeccen'])<=.1:
                slope=pi*86400./np.pi*bc*np.sqrt(aR*aR-rc*rc)/((aR*aR-bc*bc)*np.sqrt(rc*rc-bc*bc))
            g=core(s,m2,p,e)[0]*365.25
            scale=2.*np.pi*g
            envelope=10.*scale*aR*maximum(A,B)
            assert np.all(envelope<=10.*scale*aR*.500000001)
            for label,node in [('uniform',rng.uniform(-np.pi,np.pi,n)),('nodes_near_parallel',rng.normal(size=n)*np.deg2rad(20)+rng.integers(0,2,n)*np.pi)]:
                cI=np.clip(A+B*np.cos(node),-1,1)
                speed=scale*abs(cI)*np.sqrt(1.-cI*cI)
                drift=10.*aR*scale*abs(cI*B*np.sin(node))
                assert np.all(drift<=envelope+1.e-12) and np.all(drift<=10*aR*speed+1.e-11)
                row=dict(sample=sample,host=h,inner=r['inner'],nodes=label,abs_lambda=r['abs_lambda'],inner_e=t['pl_orbeccen'],
                    inner_e_limit=t['pl_orbeccenlim'],mass_median_mj=np.median(m2),a_over_R=aR,n=n,bcirc=bc,one_plus_rp_over_R=rc,duration_s_per_b=slope,
                    fraction_db10_ge_001=np.mean(drift>=.001),fraction_db10_ge_01=np.mean(drift>=.01))
                rate=np.rad2deg(speed)*1.e6
                for key,q in [('pole_deg_Myr',rate),('db10',drift),('db10_node_max',envelope),('duration_sec10',slope*drift)]:
                    row.update({key+'_'+k:v for k,v in zip(['16','50','84','95'],np.quantile(q,[.16,.5,.84,.95]))})
                out.append(row)
                if sample!='no_obliquity':draws[label][h]={'abs_lambda':lam,'pole_deg_Myr':rate,'db10':drift}
        for label,cols in draws.items():
            tests=[('planet9',[h for h in rs if int(rs[h]['planetary'])]),('all12',list(rs))] if sample=='published' else [('Gaia16',list(rs))]
            for group,hosts in tests:
                for metric in ['pole_deg_Myr','db10']:
                    X,Y=[np.column_stack([cols[h][k]for h in hosts]) for k in ['abs_lambda',metric]]
                    rho=lorho(X,Y)
                    for k in (0,1,-1):assert np.isclose(rho[k],spearmanr(X[k],Y[k])[0])
                    summary=dict(group=group,nodes=label,metric=metric,n=len(hosts),draws=n,**summarize(rho))
                    ranks.append(summary)
                    print(group,label,metric,*(round(summary[k],3)for k in ['q025','q50','q975']))
    save('forecast.csv',out);save('pole_ranks.csv',ranks)
    for sample in ['published','astrometry','no_obliquity']:
        for r in sorted([r for r in out if r['sample']==sample and r['nodes']=='uniform'],key=lambda r:-r['db10_50']):
            print(sample,r['host'],r['inner_e'],*(round(r[k],6) for k in ['db10_50','db10_95','db10_node_max_50','duration_sec10_50','duration_sec10_95']))
if __name__=='__main__':main()
