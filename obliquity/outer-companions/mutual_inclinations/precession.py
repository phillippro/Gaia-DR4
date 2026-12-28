"""A necessary geometric condition for a restricted precession history.
Initial spin aligned with inner orbit. Spin and outer axis fixed. Inner orbit
precesses on a cone of constant opening angle. No population inference here.
"""
from common import *
from ranks import Z84
from scipy.special import ndtri,ndtr
def lower(i,o,lam):
    i,o,l=np.deg2rad(np.broadcast_arrays(fold(i),fold(o),abs(wrap(lam))))
    a=np.cos(i)*np.cos(o);b=np.sin(i)*np.sin(o)
    low=abs(i-o);hi=np.maximum(low,o)
    # The inner pole defines azimuth zero. The stellar meridian is at l.
    # Max separation of those meridians for a cone < o is d+g.
    # At opening angle o the cone reaches a sightline pole.
    for _ in range(32):
        t=(low+hi)/2
        c=np.cos(t)
        d=np.arccos(np.clip((c-a)/np.maximum(1.e-15,b),-1,1))
        g=np.arcsin(np.clip(np.sin(t)/np.maximum(1.e-15,np.sin(o)),0.,1.))
        feasible=(t>=o)|(l<=d+g)
        low=np.where(feasible,low,t);hi=np.where(feasible,t,hi)
    return np.rad2deg(hi)
def crosscheck():
    # Independent brute search in the sky azimuth of the outer pole. For
    # azimuth z maximize the dot product of the stellar pole and outer axis
    # over all stellar inclinations at the given lambda.
    rng=np.random.default_rng(76611)
    mx=0.
    for i,o,l in zip(rng.uniform(60,90,120),rng.uniform(1,90,120),rng.uniform(0,180,120)):
        required=float(lower(i,o,l))
        grid=np.linspace(-np.pi,np.pi,72001)
        vals=[]
        for j in (i,180-i):
            si,so,sl=np.deg2rad([j,o,l])
            cq=np.cos(si)*np.cos(so)+np.sin(si)*np.sin(so)*np.cos(grid)
            side=np.sin(so)*np.cos(grid-sl)
            upper=np.sqrt(np.cos(so)**2+np.maximum(side,0.)**2)
            good=(cq>=0.)&(cq<=upper)
            if good.any():vals.append(np.rad2deg(np.arccos(max(cq[good]))))
        mx=max(mx,abs(min(vals)-required))
    l=np.linspace(0,180,100)
    assert np.max(abs(lower(90,90,l)-l/2))<1.e-5
    assert mx<.02,mx
    print('Maximum difference vs sky-grid optimization',mx,flush=True)
def draw_inc(r,rng,n,key):
    mean=r[key+'_i'];a=r[key+'_lo']/Z84;b=r[key+'_hi']/Z84
    z=ndtri(rng.uniform(ndtr(-mean/a),ndtr((180.-mean)/b),n))
    return half(z,a,mean,b)
def run():
    rows=[]
    rng=np.random.default_rng(25784)
    ps=by(Path('../epoch_study/raw/nea.csv'),'pl_name')
    outer=by(C/'published_joint_fits.csv')
    for r in build_joint():
        h=r['host'];n=30000
        i=draw_inc(r,rng,n,'in');o=draw_inc(r,rng,n,'out')
        lam=half(rng.normal(size=n)/Z84,r['lambda_lo'],r['lambda_deg'],r['lambda_hi'])
        phi=lower(i,o,lam)
        check=amin(i,o)
        assert np.all(phi>=check-1.e-6)
        q=np.quantile(phi,[.025,.16,.5,.84,.975])
        # This is only an order-of-magnitude check of the assumption L_out >> L_in.
        ie=float(ps[r['inner']]['pl_orbeccen'] or 0)
        oe=float(outer[h]['e'])
        lr=r['outer_mass_mj']/r['in_mass_mj']*(r['out_period_d']/r['in_period_d'])**(1/3)*np.sqrt((1-oe*oe)/(1-ie*ie))
        v=dict(host=h,inner=r['inner'],planetary=r['planetary'],abs_lambda=r['abs_lambda'],out_i=r['out_i'],
          published_lower_median=r['tilt_min'],lower_at_input_centers=r['tilt_from_point_i'],
          cone_at_input_centers=lower(r['in_i'],r['out_i'],r['abs_lambda']).item(),
          required025=q[0],required16=q[1],required50=q[2],required84=q[3],required975=q[4],
          fraction_requiring_gt40=(phi>40).mean(),fraction_requiring_gt60=(phi>60).mean(),
          Lin_ecc=ie,Lout_ecc=oe,approx_Louter_over_inner=lr)
        rows.append(v)
        print(h,'required',np.round(q,1),'momentum ratio',round(lr,1),flush=True)
    write('precession.csv',rows)
if __name__=='__main__':crosscheck();run()
