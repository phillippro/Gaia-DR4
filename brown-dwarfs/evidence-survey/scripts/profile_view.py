"""Integrate the Doppler and line shape checks without multiplying overlaps.
No Slurm sampler files required after profile_summary has exported CSVs.
"""
from robust_summary import *
import numpy as np
H=D/'spectral'/'profiles'
I=H/'injection'
def index(rows,keys):
    d={tuple(r[k] for k in keys.split()):r for r in rows}
    assert len(d)==len(rows)
    return d
def night(post):
    a=read(H/'night.csv')
    base={r['ix']:r for r in a if r['name']=='standard'}
    y={r['ix']:r for r in a if r['name']=='d50_s075'}
    profile={(r['ix'],r['term']):r for r in read(H/'profile.csv') if r['name']=='d50_s075'}
    z=np.load(H/'fit_d50_s075.npz');u=len(z['Q'])
    coefs=[float(post[('joint','mix','0')][k+'50']) for k in ('slopeEven','slopeOdd')]
    x=[]
    for j,t in enumerate(z['T']):
        i=str(t)
        obs=read(D/'spectral'/'epochs.csv')[t]
        v=z['Q'][:,j]
        E,O=[profile[i,s+'5.0'] for s in ('even','odd')]
        m=np.array([float(y[i]['velocity']),1000.*float(E['value']),1000.*float(O['value'])])
        X=np.kron(np.eye(3),v)
        np.testing.assert_allclose(X@z['v']*1000.,m,rtol=1.e-7)
        G=X@z['C']@X.T*1.e6
        c=np.r_[1.,-np.array(coefs)]
        x.append(dict(ix=i,date=obs['date'],t=y[i]['bjd'],season=int(obs['season']),BERV=obs['BERV'],
            selected=int(t in (1,2,11,13)),rigid=base[i]['velocity'],sd_rigid=base[i]['sd'],
            vel=m[0],even=m[1],odd=m[2],error_vel=sqrt(G[0,0]),error_even=sqrt(G[1,1]),error_odd=sqrt(G[2,2]),
            corr_vel_odd=G[0,2]/sqrt(G[0,0]*G[2,2]),lambda_even=coefs[0],lambda_odd=coefs[1],
            corrected=c@m,conditional_error=sqrt(c@G@c),profile_contribution=m[0]-c@m))
    summary('cd_doppler_nights',x)
    return x
def conditional(odds,post):
    main={k[0]:v for k,v in odds.items() if k[1]=='mix' and k[2]=='mix'}
    repeats=[r for k,r in odds.items() if k[1]=='mix' and k[2]!='mix']
    rows=[];loo=[]
    for c,a in main.items():
        q=[r for r in repeats if r['case']==c]
        z={k:a[k] for k in 'case profile even odd live_min min_ess worst_check max_err A0 B0 BA ABA ABB mixed peak170 near alias ln_sum ln_null ln_sat'.split()}
        z.update(n=len(q),lo=min(floats(q,'mixed')),hi=max(floats(q,'mixed')),
                 ln_span=max(floats(q,'ln_mixed'))-min(floats(q,'ln_mixed')))
        for j in '01':
            p=post[c,'mix',j]
            for lab in 'slopeEven16 slopeEven50 slopeEven84 slopeOdd16 slopeOdd50 slopeOdd84 Jb50 Jb95 ess max_weight'.split():
                z[lab+'_'+j]=p[lab]
            if j=='1':
                for lab in 'Pb16 Pb50 Pb84 Kb16 Kb50 Kb84 ms16 ms50 ms84 ms95 alphaB50 eb50 massive above100 window_Pb50 window_ms50 match10 match5 p_input'.split():
                    z[lab]=p.get(lab,'')
        ls=[r for (opt,law,rp),r in odds.items() if rp=='mix' and opt==c and law!='mix']
        assert len(ls)==7
        for r in ls:
            seq=[t for t in ls if t!=r]
            l0=lse(floats(seq,'ln_null'))-log(len(seq))
            l1=lse(floats(seq,'ln_sat'))-log(len(seq))
            loo.append(dict(case=c,drop=r['law'],mixed=exp(l1-l0),alone=r['mixed'],ln_null=l0,ln_sat=l1))
        u=floats(loo[-7:],'mixed')
        z.update(drop_law_low=min(u),drop_law_high=max(u))
        rows.append(z)
    summary('cd_doppler',rows)
    summary('cd_doppler_noise',loo)
    return main
def compare(odds,main):
    rows=[]
    for c,r in main.items():
        ref='fixed'
        if c.endswith('X') and c[:-1]+'V' in main:ref=c[:-1]+'V'
        if c.endswith('j') and c[:-1]+'f' in main:ref=c[:-1]+'f'
        if c==ref or '-' in c or r['profile']!=main[ref]['profile']:continue
        assert r['case']!=ref
        for (opt,law,rep),x in odds.items():
            if opt!=c or rep!='mix':continue
            alt=odds[ref,law,rep]
            lsum=float(x['ln_sum'])-float(alt['ln_sum'])
            delta=float(x['ln_null'])-float(alt['ln_sat'])
            rows.append(dict(case=c,reference=ref,law=law,ln_with_coupling=lsum,
              ln_coupled0_over_fixed1=delta,ln_coupled1_over_fixed1=float(x['ln_sat'])-float(alt['ln_sat']),
              log10_coupled0_over_fixed1=delta/log(10.),BF_baseline=alt['mixed'],BF_response=x['mixed']))
    summary('cd_doppler_coupling',rows)
    tests=[]
    for key,cond in main.items():
        if '-' not in key:continue
        fold,c=key.split('-')
        if c not in ['joint','fixed']:continue
        z=main[c]
        d=float(z['ln_mixed'])-float(cond['ln_mixed'])
        meta=dict(fold=fold,response=c,BF_full=z['mixed'],BF_train=cond['mixed'],ln_predict=d,predict=exp(d))
        other=fold+'-fixed'
        if c=='joint' and other in main:
            v=main[other]
            for key,baseline in [('sum','sum'),('null','sat'),('null','null'),('sat','sat')]:
                diff=float(z['ln_'+key])-float(cond['ln_'+key])-float(main['fixed']['ln_'+baseline])+float(v['ln_'+baseline])
                meta['ln_pred_joint_'+key+'_vs_fixed_'+baseline]=diff
            meta['train_ln_joint0_over_fixed1']=float(cond['ln_null'])-float(v['ln_sat'])
            meta['train_ln_coupling']=float(cond['ln_sum'])-float(v['ln_sum'])
        tests.append(meta)
    summary('cd_doppler_hold',tests)
def injections(main):
    if not (I/'results_real.csv').exists():return
    amps=index(read(I/'amplitudes_real.csv'),'case joint')
    out=[]
    for r in read(I/'results_real.csv'):
        o=r.copy();tag=r['case']
        for key in ('mean','sigma','lnB','ess','max_w','even','odd'):
            o['known_'+key]=amps[tag,'1'][key]
        key='mock'+tag
        if key in main:
            g=next(q for q in read(R/'cd_doppler.csv') if q['case']==key)
            for col in ('mixed','lo','hi','match10','match5','Pb50','Kb50','ms50'):o['blind_'+col]=g[col]
        if tag in ('plus','minus'):
            o['delta_k']=float(o['known_mean'])-float(amps['real','1']['mean'])
        out.append(o)
    summary('cd_doppler_injections',out)
def main():
    names=[a for a in ('basis','test','more','val','inject','injectmore','nod','nod2','nod3','bands','orders','external','extmore','nonlinear','nonvar','nonextra','gain','gainref','cp0','cp1','cp2','earth0','earth1','earth2') if (H/('odds_'+a+'.csv')).exists()]
    if not names:names=['first']
    if 'basis' not in names and 'first' not in names:
        print('Waiting for full reference');return
    print('Fit groups',*names)
    odds=index([r for key in names for r in read(H/('odds_'+key+'.csv'))],'case law rep')
    post=index([r for key in names for r in read(H/('posterior_'+key+'.csv'))],'case law satellite')
    night(post)
    base=conditional(odds,post);compare(odds,base);injections(base)
    v=stack('spectral/profiles/future_validation_*.csv')
    if len(v)==72:summary('cd_doppler_power',v)
    summary('cd_doppler_period',stack('spectral/profiles/period_?.csv'))
    summary('cd_doppler_tracers',read(H/'earth_summary.csv'))
if __name__=='__main__':main()
