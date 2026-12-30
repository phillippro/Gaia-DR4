"""Joint astrometric mass function, sky-plane predictions, velocity and image holdouts.

The four keys have different coverage and confusion. Do not switch the
J0147 baseline back to unresolved infrared data. Do not impose a prior on
observer-facing orbital nodes. All predicted RVs have a global +/- ambiguity.
"""
import physics as ph
from confusion import Test
ph.Plates=Test
from physics import *
cases=dict(w04='-ps-tm-wise',w09='-ps-resolved',w12='-ps-tm-wise',w21='-ps-tm')
main_names={k:k+'-fine-deltaPi'+v for k,v in cases.items()}
def ti(h,a,j=1):
    s=62+h.start+4*h.members.index(j)
    M=a['coeff'][:,s:s+4].reshape(-1,2,2)*a['Z'][:,4*j+3,None,None]
    alpha=a['AB'[j]+'alpha']
    # Complete two sky axes to a scaled orthonormal pair. The third row is
    # determined only up to an overall sign. Pick a continuous branch relative
    # to the larger element when evaluating a series of dates for the same draw.
    D=alpha[:,None,None]**2*np.eye(2)[None]-M.transpose(0,2,1)@M
    g,V=np.linalg.eigh(D);z=np.sqrt(np.maximum(g[:,-1],0.))[:,None]*V[:,:,1]
    assert np.max(abs(D-z[:,:,None]*z[:,None,:])/(1.+alpha**2)[:,None,None])<1.e-10
    vel=np.linalg.norm(z,axis=1)/a['pi']*KV*T/a['BP']/np.sqrt(1.-a['Be']**2)
    assert j==1 and np.allclose(vel,a['BK'],rtol=1.e-6,atol=1.e-8)
    return M,z
def track(a,M,z,t,j=1):
    s='AB'[j]
    P,e,b=a[s+'P'],a[s+'e'],a[s+'epoch']
    x=shape(t,P,e,b)
    y=x[:,0]+e;u=x[:,1]/np.sqrt(1.-e**2)
    # d(x,y)/dt has units of inverse days. z in mas, pi in mas.
    v=np.column_stack([-u,y*np.sqrt(1.-e**2)])*(T/(P*(1.-e*y)))[:,None]
    return np.einsum('bij,bj->bi',M,x),np.einsum('bi,bi->b',z,v)/a['pi']*KV
def relative(h,a,t,mat,par=None):
    x=a['coeff'];u=t/Y;c=h.corr
    d=1.+t*np.dot(h.data[:,0],h.data[:,8]-1.)/np.dot(h.data[:,0],h.data[:,0])
    loc=(x[:,[37,39]]+c[[4,6]]+u*(x[:,[38,40]]+c[[5,7]]))*d
    loc+=.5*u**2*(x[:,43:45]-x[:,41:43])
    if h.K==19:loc+=u**3/6.*(x[:,47:49]-x[:,45:47])
    if par is not None:loc+=a['deltaPi'][:,None]*np.asarray(par)
    for j in h.members:loc+=d*(1. if j else -1.)*track(a,*mat[j],t,j)[0]
    return loc
def compare(h,a,W):
    mat={j:ti(h,a,j)for j in h.members};out=[]
    for r in read(HERE/'field'/'miri_plate.csv'):
        d=float(r['t'])
        xy=relative(h,a,d,mat,ll.qrow(r,'pfE','pfN'))
        obs=np.array(ll.qrow(r,'east','north'))
        se,sn,cov=ll.qrow(r,'se','sn','cov')
        for added in [0.,15.,30.]:
            if added!=15. and r['model']!='scale':continue
            C=np.array([[se*se,cov],[cov,sn*sn]])+np.eye(2)*added**2
            z=xy-obs
            chisq=np.einsum('bi,bi->b',z@np.linalg.inv(C),z)
            l=-.5*chisq-.5*np.linalg.slogdet(C)[1]-np.log(T)
            for law in ('flat','gauss','disk'):
                w=W[law]
                if not w.sum():continue
                w=w/w.sum();D=np.sum(z*w[:,None],axis=0)
                C0=C+(z-D).T@((z-D)*w[:,None])
                v=logsumexp(l,b=w)
                result=dict(key=h.key,case=h.name,m=h.mask,date=r['date'],atlas=r['atlas'],model=r['model'],added=added,law=law,logpred=v,
                    neff=1./np.sum(w*w),distance=np.sqrt(D@np.linalg.solve(C0,D)),dx=-D[0],dy=-D[1],pred_x=obs[0]+D[0],pred_y=obs[1]+D[1],
                    std_x=np.sqrt(C0[0,0]),std_y=np.sqrt(C0[1,1]),tail=np.dot(w,np.exp(-.5*chisq)))
                out.append(result)
    return out
def weighted(q,w):
    return np.dot(q,w)/w.sum()
def angles(q,w,x,y):
    a=np.arctan2(x,y);phi=np.arctan2(weighted(np.sin(a),w),weighted(np.cos(a),w))
    q['concentration']=weighted(np.cos(a-phi),w)
    vals=(a-phi+np.pi)%T+phi-np.pi
    qstats(q,'pa',w,np.rad2deg(vals))
    pivot=360.*np.floor(q['pa50']/360.)
    for c in [v for v in q if v.startswith('pa')]:q[c]-=pivot
def dilute(h,a,W):
    out=[]
    for M0 in sorted(set([13.,30.,50.,80.,h.meta[3]*J])):
        for beta in (0.,.02,.05,.1,.2,.3):
            m,sep=relatives(a,M0,beta)
            betaMax=.5-np.cbrt(a['func']/(2.*M0))
            assert np.all((m<=M0)==(beta<=betaMax))
            if beta==0.:
                m2=minimum(M0/J,a['Balpha'],a['pi'],a['BP'])
                assert np.max(abs(m-m2))<2.e-5
            for law in ('flat','gauss','disk'):
                w=W[law]
                if not w.sum():continue
                w=w/w.sum()
                r=dict(key=h.key,case=h.name,law=law,primary=M0,beta=beta,ess=1./np.dot(w,w),
                       below13=weighted(m<13.,w),below1=weighted(m<1.,w),ordered=weighted(m<=M0,w),above80=weighted(m>80.,w))
                for label,y in [('mass',m),('sep',sep),('maxlight',betaMax),('ratio',m/M0),('min_total',8.*a['func']),('min_primary',4.*a['func'])]:
                    qstats(r,label,w,y)
                out.append(r)
    return out
def predict(h,a,W):
    M,z=ti(h,a);w=W['flat'];w=w/w.sum()
    n=len(w);Mb=h.meta[3]*J
    m,sep=relatives(a,Mb,0.)
    ratio=m/(m+Mb)
    assert np.max(abs(a['Balpha']-ratio*sep))<1.e-5
    out=[];times=[60637.57,60744.34] if h.key=='w12' else [60567.41] if h.key=='w04' else []
    v1=None
    grid=[(str(y)+'-'+str(i+1).zfill(2),51544.5+(y-2000.+(i+.5)/12.)*Y)for y in range(2027,2033)for i in range(0,12,2)]
    for label,mjd in [(str(t),t)for t in times]+grid:
        u,v=track(a,M,z,mjd+2400000.5-ll.JD)
        x,y=(-u/ratio[:,None]).T
        q=dict(key=h.key,case=h.name,tag=label,mjd=mjd,primary=Mb,beta=0.)
        asep=np.hypot(x,y);rvel=abs(v/ratio)
        for k,t in [('sep',asep),('x',x),('y',y),('RV',abs(v)),('dRV',rvel),('RVdiff',abs(v-v1)if v1 is not None else abs(v)*0),
                    ('bias10',np.linalg.norm(u,axis=1)*.1/ratio)]:
            qstats(q,k,w,t)
        for cut in (10,20,25,30,40,50):q['above'+str(cut)]=weighted(asep>=cut,w)
        for cut in (5,10,15,20):q['split'+str(cut)]=weighted(rvel>=cut,w)
        angles(q,w,x,y);out.append(q)
        if v1 is None:v1=v
        if h.key=='w12' and mjd in times:
            file=ROOT/f'koapredict_{nam(h.name)}_{round(mjd)}.npz'
            np.savez_compressed(file,zvel=v,east=x,north=y,f=ratio,M=Mb,pi=a['pi'],mass=m)
    return out
def go(h,a,ln,task):
    physical(h,a)
    W=weights(h,a)
    if task=='miri':
        return compare(h,a,W)
    elif task=='dilute':
        return dilute(h,a,W)
    elif task=='predict':
        return predict(h,a,W)
    elif task=='summary':
        return [profile(h,a,w,ln,l)for l,w in W.items()]
    raise ValueError(task)
def from_case(c,mask,task):
    args=load_base(c,mask)if mask else load_bend(c)
    return go(*args,task)
bends=('','-bend-low','-bend','-bend-high','-bend-jerk-low','-bend-jerk','-bend-jerk-high')
def main():
    idx=int(os.environ.get('SLURM_ARRAY_TASK_ID',0));task=sys.argv[1]
    PRED.mkdir(exist_ok=True)
    k=KEYS[idx%4];c=main_names[k];s=['','-span-diffuse']
    if task in ('forecast','velocity'):
        c+=s[idx//4]
        args=load_base(c,2)
        sequence=('predict',) if task=='velocity' else ('dilute','predict','summary')
        for op in sequence:
            r=go(*args,op)
            print(c,op,len(r),flush=True)
            write(PRED/f'{op}_{k}_{idx//4}.csv',r)
    elif task=='miri':
        prefix='w04-fine-deltaPi'+('','-ps','-ps-tm','-ps-tm-wise')[idx]
        out=[]
        for c,m in [(prefix+t,0)for t in bends]+[(prefix,2)]+([(prefix+'-span-diffuse',2)]if idx else []):
            r=from_case(c,m,'miri')
            out+=r
            print(c,m,len(r),r[0],flush=True)
        write(PRED/f'check_image_{idx}.csv',out)
    elif task=='assign':
        keys=sys.argv[2].split(',')
        j,i=divmod(idx,len(keys))
        k=keys[i]
        code=int(sys.argv[3][j%len(sys.argv[3])])
        one(main_names[k],code,int(sys.argv[5])+j//len(sys.argv[3]),int(sys.argv[4]))
    elif task=='resolved':
        name=sys.argv[2].split(',')[idx]
        c='w09-fine-deltaPi-ps-'+name
        parts=[(c,2)]
        if name=='resolved':parts+=[(c,i)for i in (1,3)]
        if 'span' not in name and 'skip' not in sys.argv:parts+=[(c+tag,0)for tag in bends]
        out=[]
        for p,m in parts:
            r=from_case(p,m,'summary');out+=r;print(p,m,r[0]['lnZ'],flush=True)
        write(PRED/f'all09_{name}.csv',out)
if __name__=='__main__':main()
