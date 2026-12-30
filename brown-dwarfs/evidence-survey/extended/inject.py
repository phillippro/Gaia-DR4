"""Blind recovery on the two Gaia tracks, with the orbit assigned to A or B."""
import analysis as study
import geometry as geo
from analysis import ll,read,HERE,sys,os,np
geo.R=HERE/'geometry'
geo.NSS=study.COND
geo.D=study.I
geo.P=HERE
geo.KEYS=[r['key'] for r in study.LIST if r['key'] not in ('lsr','j0429','j0428')]
def axes(key):
    if key in ll.CLOSE:
        case=key+('-nss' if key in study.COND else '')
        a=[read(HERE/'results'/('fit_%s_0_%d.csv'%(case,r)))[0] for r in (0,1)]
        return np.median([ll.qrow(y,'pi50','MA50','MB50') for y in a],axis=0)
    a,b=ll.SCALES[key]
    return float(ll.GA[ll.SYSTEMS[key]['a_id']]['parallax']),a*ll.J,b
geo.axes=axes
if __name__=='__main__':
    action=sys.argv[1]
    keys=geo.KEYS
    if action=='check':
        out=[]
        for key in keys:
            for case in ('shared','solo','angle'):
                a=geo.Dual(key,case)
                U=np.random.default_rng(74021).random((113,6))
                p,b,s=a.signal(U,10.,300.,1)
                t,c,h=a.signal(U,10.,300.,0)
                # A at the opposite displacement produces the same relative
                # curve. Summing the two positive templates should agree with
                # projection of the entire common template.
                trace=a.shape(U[:,1:],p)
                ref=(trace*b[:,None])@a.H.T
                np.testing.assert_allclose(p,t)
                np.testing.assert_allclose(s+h*b[:,None]/c[:,None],ref,atol=1.e-9)
                out.append(a.meta)
        ll.write(HERE/'geometry_checks.csv',out)
        print('checked',len(out),max(x['err'] for x in out))
    elif action=='search':
        i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
        case=('shared','solo','angle')[i//len(keys)]
        key=keys[i%len(keys)]
        geo.run(key,case,8192,2048)
    elif action=='ephem':
        i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
        key=['v478','j1743','den2200'][i]
        geo.run(key,'raw',8192,2048)
    else:raise ValueError(action)
