"""Produce compact detector stamps with local Jacobians of the Keck maps."""
from ao_scale import *
from collections import Counter
def select(k):
    src='w34'if k=='w34a'else k
    a=rd(A/f'peaks_{src}.csv')
    if k=='w07':
        keep=[r for r in a if -1.5<float(r['offB_e'])<-.7 and -4.<float(r['offB_n'])<-3.15]
        assert len(keep)==36
    elif k=='w05':
        keep=[r for r in a if float(r['dB'])<.47]
        assert len(keep)==8
    elif k=='w25':
        keep=[r for r in a if r['cam']=='narrow'and r['rank']=='0' and r['date']!='2005-08-01' and
              float(r['det'])>100. and min(float(r['x']),float(r['y']))>=38.]
        assert len(keep)==34
    elif k=='w34a':
        keep=[r for r in a if r['cam']=='narrow' and r['pupil']=='clear' and r['date']>='2011-06-22' and r['rank']=='0']
        assert len(keep)==44
    elif k=='w34':
        keep=[r for r in a if r['cam']=='narrow'and r['pupil']=='clear'and r['date']in ('2011-06-22','2019-06-12','2012-04-04')
              and float(r['dB'])<.9]
    else:raise KeyError(k)
    assert len(set(r['file']for r in keep))==len(keep)
    return sorted(keep,key=lambda r:int(r['i']))
def basis(x,y):
    return np.column_stack((np.ones_like(x),x,y,x*x,y*y,x*y,x*x*x,y*y*y,x*x*y,x*y*y))
def prepare(root,k):
    q=select(k)
    a=root/'nirc2'/('w34'if k=='w34a'else k)
    with np.load(a/'chips.npz')as z:
        index=[int(r['index'])for r in q]
        p=z['raw'][index];s=z['bg'][index]
    u,v=np.meshgrid(np.linspace(-36.,36.,19),np.linspace(-36.,36.,19))
    J=basis(u.ravel(),v.ravel())
    mats=[];err=[]
    for r in q:
        x0,y0=float(r['x']),float(r['y'])
        step=np.vstack((x0+u.ravel(),y0+v.ravel()))
        item=[]
        for mode in ('sky','header','raw','flip','other'):
            full=location(root,r,step,mode)
            target=(full-full[:,len(J)//2,None]).T
            fit=np.linalg.lstsq(J,target,rcond=1.e-12)[0]
            item.append(fit)
            err.append(np.max(abs(target-J@fit)))
        mats.append(item)
    q0=A/'stamps'
    q0.mkdir(exist_ok=True)
    save(q0/(k+'.csv'),q)
    np.savez_compressed(q0/(k+'.npz'),raw=p,bg=s,mat=np.stack(mats),err=np.reshape(err,(len(q),-1)))
    print(k,len(q),Counter(r['filter']for r in q),max(err),flush=True)
if __name__=='__main__':
    for k in sys.argv[2:]:prepare(Path(sys.argv[1]),k)
