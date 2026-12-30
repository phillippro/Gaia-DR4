"""Direct nonlinear image solutions of the two stellar pairs.

Allow the radial position, velocity, dynamical mass, brightness ratio
and astrometric state of A to move together. Fits at a prior limit
are diagnostic branches only, not unconstrained orbital measurements.
"""
from direct_arc import *
from host_arc import host
def make_detector(code,form='common'):
    a=host(code,form)
    d=Detector(code,form,a)
    d.lt[8+d.index]=np.log(.002)
    d.lt[4]=-13.
    d.lt[6],d.gt[6]=a.flim
    return d
def direct(tag,code,form,depth,run):
    d=make_detector(code,form)
    z=Depth(d.arc,depth).fit()
    start=d.nominal(z.x)
    start[5]*=run
    start=np.clip(start,d.lt+1.e-7,d.gt-1.e-7)
    fit=d.fit(start)
    h=d.info(fit)
    row=dict(tag=tag,code=code,form=form,from_depth=depth,run=run,**h)
    print(code,depth,run,*[round(h[k],6)for k in ('status','loss','dL','mass','period','F','ecc','ratio','sep','baryE','baryN','rmsd','verify')],flush=True)
    base=WIN/tag;base.mkdir(exist_ok=True)
    stem=code+'_'+form+'_'+str(depth)+'_'+str(run)
    save(base/f'search_{stem}.csv',[row])
    np.savez_compressed(base/f'solution_{stem}.npz',p=fit.x,x=z.x,orbit=d.orbit,H=d.J.T@d.J,amp=d.amp,
           score=d.L,chi=d.chi,ids=d.q.tid)
def baseline_host(tag,code,form,depth=.36,run=1):
    d=make_detector(code,form)
    file=WIN/tag/f'solution_{code}_{form}_{depth}_{run}.npz'
    with np.load(file)as z:
        p=z['p'];d.loss(p)
        assert max(abs(d.L-z['score']))<1.e-5
        assert np.array_equal(d.q.tid,z['ids'])
    return d,p
if __name__=='__main__':
    tag,codes,forms,depths,runs=sys.argv[1:6]
    m=list(product(codes.split(','),forms.split(','),map(float,depths.split(',')),map(int,runs.split(','))))
    direct(tag,*m[int(os.getenv('SLURM_ARRAY_TASK_ID',0))])
