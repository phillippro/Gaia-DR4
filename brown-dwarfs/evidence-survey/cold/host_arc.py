"""Conditional orbit of a stellar primary's partially resolved neighbour.

Fit each A alone. Leave out B, radial velocities and all catalogue
astrometric means. The reference parallax sets angular units only.
The broad mass and mass fraction limits are sensitivity choices.
"""
from anomaly_arc import *
from host_binary import dataset
import psf_sky as sky
from pathlib import Path
def spec(code):
    name='a'+code[1:3];v=code[3:]
    method,train='camera','full'
    if v in ('odd','even','low','high','fov1','fov2'):train=v
    elif v in ('qcamera','qfield','field'):method=v
    else:assert v in ('','jerk','det')
    model={'det':'arc_drift_det_cell','jerk':'jerk_drift_four_cell'}.get(v,'arc_drift_cell')
    tag='hQ'if method[0]=='q'else('hPart'if train!='full'else 'hAb')
    return name,method,model,train,tag
def image(code,local=False):
    name,method,model,train,tag=spec(code)
    if local:tag='htLocal'
    u,q=dataset(name,method)
    path=WIN/tag/f'abs_{name}_{method}_{model}_{train}_nominal.npz'
    if train=='full':
        a=sky.Absolute(u,q,model,train,True)
        with np.load(path)as x:
            assert np.array_equal(a.obs.tid,x['tid'])and a.tag==list(x['tag'])
            p=x['p'];a.residual(p)
            assert max(abs(x['chi']-a.chi))<3.e-5
    else:
        a=sky.Absolute(u,q,model,train)
        p=a.fit()
        assert int(a.status)>0
    if name=='a23':return name,a,p,21.59,2.85
    return name,a,p,20.75,1.35
def transfer(code,a,form):
    # One N(0,1) coefficient per column. The field-star calibration
    # remains frozen. These perturbations alter centring only, allowing
    # the components to have different PSF or colour residuals.
    q=a.obs;units=2.0 if code.startswith('h23')else 1.0
    z=[]
    if 'angles'in form or 'odd'in form:
        modes=np.arange(2.,9.) if 'angles'in form else np.array([3.,5.])
        th=modes*q.theta[:,None]
        amp=units/np.sqrt(len(modes))
        if 'soft'in form:amp*=.4
        if 'broad'in form:amp*=2.
        z.extend([amp*np.cos(th),amp*np.sin(th)])
    if 'wings'in form:
        # Model an unknown bias as a smooth function of projected
        # separation plus separate edge responses at each AL end.
        x=a.dx/np.max(abs(a.dx))
        f=np.polynomial.chebyshev.chebvander(x,8)[:,[0,2,3,4,5,6,7,8]]
        pos=a.pos+(1.-a.r)*a.dx
        edge=np.exp(-.65*np.maximum(0.,np.c_[pos,a.m-1.-pos]))
        z.extend([.45*units*f,1.5*units*edge])
    if z or 'chrom'in form:z.append(.40*q.cf[:,None])
    if not z:return None
    v=np.column_stack(z)
    if 'symm'in form:return -.5*v,.5*v
    return np.zeros_like(v),v
def host(code,form='common',local=False):
    inputs=image(code,local)
    extra=transfer(code,inputs[1],form)
    a=Empirical(code,form,nj=168,external=inputs,extra=extra)
    if 'hold161' in form or 'hold82' in form:
        # Condition on a measured image waveform on A2. This does not
        # give it a prior probability, and must not be used for detection.
        assert code=='h30'
        k='hScan/search_h30_fixed_base.csv' if 'hold161'in form else 'hControl/search_h30_fixed_scan.csv'
        y=next(r for r in rd(WIN/k) if r['side']=='2'and r['fold']=='all')
        x=np.array([float(y['x'+str(i)])for i in range(4)])
        f=T*a.t*Y/float(y['P'])
        z=np.column_stack([np.cos(f)[:,None]*a.U,np.sin(f)[:,None]*a.U])@x
        assert max(abs(z))<=float(y['axis'])+1.e-6
        a.Rcurve=a.Rcurve-z
    a.reference_order=228
    a.flim=(.04,.50) if 'ordered'in form else (.04,.85)
    if a.k=='a23':
        a.mlim=(160.,1700.)
        if 'widemass'in form:a.mlim=(80.,3200.)
    else:
        a.mlim=(60.,900.)
        if 'widemass'in form:a.mlim=(30.,1750.)
    a.plim=(2.,2000.)
    return a
def main():
    tag,codes,forms,power,level=sys.argv[1:6]
    pairs=list(product(codes.split(','),forms.split(',')))
    r,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(pairs))
    code,form=pairs[i]
    a=host(code,form,'--local'in sys.argv)
    a.diagnostics()
    option=Anomaly(a,r)
    if a.k=='a23':
        option.f=[.25,.35,.41,.20][r%4];option.sf=.23
    # Both senses of velocity inclination are important for this
    # geometry. Use nearly symmetric discrete branch probabilities.
    option.p0=.5 if r%2 else .62
    if '--depth'in sys.argv:
        offset=.12+.76*((r*.618034+.5)%1.)
        option=Proposal(a,18,offset,1.26 if r%2 else 1.12)
        d=WIN/tag;d.mkdir(exist_ok=True)
        save(d/f'proposal_{code}_{form}_{r}.csv',[dict(tag=tag,code=code,form=form,rep=r,offset=offset,**e)for e in option.meta])
    compute(tag,code,form,int(power),r,level,a,option)
if __name__=='__main__':main()
