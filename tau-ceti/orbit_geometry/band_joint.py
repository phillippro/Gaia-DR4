"""Additional checks on the 350 µas, 7 m/s, three-score comparison only."""
from band_check import *
from audit_geometry import direct
from scipy.optimize import minimize

def find():
    lock()
    g,c=get();h=records();H,y,_=weighted(h,'group')
    L=operator(g,'base')
    v=[g[tag+'_held'].values for tag in TAGS]
    anchor=read('band_common_7').query("tag=='both_external' and alpha==350").iloc[0]
    assert anchor.result=='unresolved' and anchor.i_deg==0.
    def orientation(x):
        p,phi,u,k=x[:4]
        return np.arcsin(p*KFACTOR*k/350.),np.pi/2-phi-u,u
    def cost(x):
        ga=L@direct(g,x[0],350.,*orientation(x))[0]
        hi=H@direct(h,x[0],350.,*orientation(x))[0]
        return np.array([(rms(r-ga)/rms(r))**2-1. for r in v]+[(rms(y-hi)/rms(y))**2-1.])
    x0=[anchor.days,np.deg2rad(90.-anchor.node_deg),0.,0.,anchor.high_max_fraction]
    check(max(cost(x0)),x0[-1])
    best=x0
    for k in (0.,3.5,7.):
        for u in np.arange(8)*np.pi/8:
            x=[*x0[:2],u,k,x0[-1]]
            z=minimize(lambda a:a[-1],x,method='SLSQP',bounds=[(365.,370.),(-6.,6.),(-8.,8.),(0.,7.),(-.2,.2)],
                         constraints=[dict(type='ineq',fun=lambda x:x[-1]-cost(x))],options=dict(ftol=1.e-12,maxiter=300))
            if max(cost(z.x))<max(cost(best)):best=z.x
    p,phi,u,k,_=best
    i,o,w=np.rad2deg(orientation(best))
    losses=cost(best)
    high=max(losses)
    print('joint maximum',high,p,i,o,w,k,losses,flush=True)
    coeff=projected(i,o,w)*350.
    check(score(h,'group',wave(h,p)[0]@coeff)/score(h,'group',0.)-1.,losses[-1])
    s=st.tau_star()
    for j,tag in enumerate(TAGS):
        m,Y0,X=residual(s,tag)
        check((rms(held(s,m,Y0-wave(g,p)[0]@coeff,X))/rms(held(s,m,Y0,X)))**2-1.,losses[j])
    return dict(days=p,i_deg=i,node_deg=o%360,u_deg=w%360,K=k,median=losses[0],weighted=losses[1],hip=losses[2],upper=high)


def test_grid():
    # Non-negative joint loss has already been established with K <= 7
    # on all but one sense and one 5-day block. Re-evaluate that block
    # at each exact grid period with a pointwise amplitude ceiling.
    g,c=get();h=records();L,r,_=weighted(h,'group')
    part=read('band_refined').query("tag=='both_external' and alpha==350")
    z=part[part.low<=0]
    assert len(z)==1 and z.start.iloc[0]==365 and z.sign.iloc[0]==-1
    elsewhere=part[part.low>0].low.min()
    t=read('band_rv')
    assert len(t)==6006 and t.K95.max()<7.
    hi=t.groupby('days').K95.max()
    base=t.query("case=='standard'").set_index('days').K95
    out=[]
    for p in np.arange(3650,3701)/10:
        # A degenerate interval [p,p] has exactly zero period allowance.
        grid=np.array([p,p])
        u=Geometry(g,'base',grid)
        w=Geometry(h,'base',grid,custom=L)
        assert u.step==w.step==0.
        for name,K in [('standard',base.at[p]),('max_six',hi.at[p])]:
            ms=[loss_mesh(u,g[tag+'_held'].values,-1,350.,K,8192)[0] for tag in TAGS]
            ms.append(loss_mesh(w,r,-1,350.,K,8192)[0])
            low=np.maximum.reduce(ms).min()
            out.append(dict(days=p,rule=name,K_limit=K,low=low,elsewhere=elsewhere))
    save('band_disk_cells',out)
    for label,x in pd.DataFrame(out).groupby('rule'):
        print('Minimum necessary inequality',label,min(x.low.min(),elsewhere),flush=True)

def main():
    ex=find()
    assert ex['upper']<0 and ex['K']<=7.
    save('band_joint_example',[ex])
    test_grid()
if __name__=='__main__':main()
