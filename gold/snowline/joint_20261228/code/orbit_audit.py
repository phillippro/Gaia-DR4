"""Cross-check median estimates and the local mode ambiguity for HD 73526. Diagnostic only."""
from pairs import *
from likelihood import Likelihood,Joint,rdata,gdata

def median_checks():
    rows=read(R/'nonlinear.csv')
    base=by(read(R/'masses.csv'),'planet')
    checks=[];out=[]
    for row in rows:
        if int(row['accepted'])!=1:continue
        a=base[row['planet']]
        ratio=float(row['q50'])/float(a['raw_q50'])
        np.testing.assert_allclose(ratio,float(row['ratio_to_grid']))
        lo=max(float(row['q16']),float(a['q16']))
        hi=min(float(row['q84']),float(a['q84']))
        checks.append(dict(planet=row['planet'],grid_flag=row['grid_quality'],grid_median=row['grid_mass'],adopted_median=a['q50'],
               nonlinear_median=row['q50'],ratio_to_grid=ratio,absolute_change=abs(ratio-1.),large_change=int(abs(ratio-1.)>.2),
               overlaps_adopted=int(lo<=hi)))
    save(R/'mass_comparison.csv',sorted(checks,key=lambda x:-x['absolute_change']))
    print('Mass comparison',len(checks),np.median(arr(checks,'absolute_change')),sum(arr(checks,'overlaps_adopted')),flush=True)
    return checks

def profile():
    # Split midway between two period modes. Use the same 36 velocity means and the same errors for both.
    store=Store();data=load(R/'rv_modes.npz');host='HD73526'
    pair=Pair(store,host,data)
    sky=pair.sky
    family=groups(read(D/'anchors.csv'),'host')[host]
    assert family[-1]['planet']=='HD 73526 c' and family[0]['planet']=='HD 73526 b'
    init=pair.init.copy()
    grids=[]
    def reorient(z):
        lp,lk,ec,es,l,u,o=z.T
        p=np.exp(lp);e=np.hypot(ec,es);w=np.arctan2(es,ec)
        B=sky.vectors(p,e,w,l-w-C*pair.t0/p)
        coef=np.linalg.lstsq(B.transpose(0,2,1).reshape(len(B),-1),sky.data,rcond=None)[0].reshape(2,4)
        norm1=np.linalg.norm(coef[:,:2],axis=1)
        ci=np.clip((coef[:,:2]*coef[:,2:]).sum(1)/np.maximum(norm1**2,1.e-9),-.9,.9)
        z[:,5]=np.arctanh(ci);z[:,6]=np.arctan2(coef[:,1],coef[:,0])
        return z
    full=load(R/'nonlinear.npz');position=list(full['planet']).index('HD 73526 c')
    zz=full['samples'][position]
    chosen=np.argmin(abs(zz[0]-np.median(zz[0]))+5*abs(zz[4]-np.median(zz[4])))
    p,q,a,m,e,mini,ci,node,K,w,ph,pl=zz[:,chosen]
    alt=init.copy()
    alt[1]=[np.log(p),np.log(K),e*np.cos(w),e*np.sin(w),(ph+w+C*pair.t0/p)%C,np.arctanh(ci),node]
    for branch in ['shorter','longer']:
        low=pair.lb.copy();high=pair.ub.copy()
        if branch=='shorter':high[7]=np.log(382.)
        else:low[7]=np.log(382.)
        trials=[]
        for seed,original in enumerate([init.copy(),alt.copy()]):
            z=original.copy()
            z[1,0]=np.log(378. if branch=='shorter' else 385.5)
            reorient(z)
            for mirror in [(1,1),(-1,1),(1,-1),(-1,-1)]:
                x=z.copy()
                x[:,5]*=np.array(mirror)
                def f(v):return pair.residual(v)
                s=least_squares(f,x.ravel(),x_scale='jac',bounds=(low,high),ftol=1.e-8,xtol=1.e-9,max_nfev=360)
                rr,al,prior,a,plx=pair.arrays(s.x[None])
                out=dict(branch=branch,seed=seed,mirror_b=mirror[0],mirror_c=mirror[1],status=s.status,
                       cost=2*s.cost,rv_chi2=float(np.sum(rr**2)),sky_chi2=float(np.sum(al**2)),prior_cost=float(np.sum(prior**2)),
                       parallax=plx[0])
                for tag,vals in zip(('b','c'),s.x.reshape(2,7)):
                    p,k,ec,es,angle,t,node=vals
                    ecc=np.hypot(ec,es)
                    out.update({tag+'_period':np.exp(p),tag+'_eccentricity':ecc,tag+'_K':np.exp(k),
                               tag+'_q':fromK(np.exp(p),pair.M,np.exp(k),ecc,np.tanh(t)),tag+'_i':np.degrees(np.arccos(np.tanh(t)))})
                out['on_split']=int(abs(out['c_period']-382)<.005)
                out['on_angle_bound']=int(max(abs(s.x[[5,12]]))>4.38)
                trials.append(out)
        print('Profile minima',min(trials,key=lambda t:t['cost']),flush=True)
        grids.extend(trials)
    save(R/'hd73526_modes.csv',grids)

def influence():
    full=load(R/'nonlinear.npz');key='HD 73526 c'
    replacement={key:full['samples'][list(full['planet']).index(key)]}
    ga=Likelihood(gdata(draws=192))
    rows=[]
    for name,cfg in [('base',{}),('other_mode',dict(external=replacement)),('omit_star',dict(omit={'HD73526'}))]:
        t=Likelihood(rdata(draws=192,blocks=1,**cfg))
        for f in ['fixed','small_grains','early']:
            g=Joint(ga,t).template(f)
            rows.append(dict(scenario=name,feature=f,n=t.n,slope=g.slope(0.),doubling=g.delta(1.)))
    save(R/'hd73526_influence.csv',rows)
if __name__=='__main__':
    median_checks();profile();influence()
