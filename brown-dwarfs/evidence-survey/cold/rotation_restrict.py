"""Importance sampling for J1316 with a common upper mass on both copies.

The mass of the A perturbation is a fixed multiple of the mass on B
for each realization of both binaries. Integrate only the allowed
log interval and carry its length into all three likelihoods. Use
an explicit mixture to cover the stellar aliases, with full support
at all periods. The location of a proposal is not an extra prior.
"""
from paired_signal import *
from variable_arc import empirical
import time
LP=np.log(600.);LM=np.log(13.)
INTERVAL=[(.5,300.,.48),(40.,150.,.24),(60.,65.,.06),(70.,74.,.06),(88.,100.,.12),(112.,138.,.04)]
def design(x,hi):
    ranges=np.array(INTERVAL)
    ends=np.cumsum(ranges[:,2]);assert abs(ends[-1]-1.)<1.e-9
    y=x[:,:7].copy()
    j=np.searchsorted(ends,x[:,7],side='right')
    a,b,c=ranges[j].T
    p=a*(b/a)**x[:,1]
    y[:,1]=np.log(p/.5)/LP
    q=sum(w*LP/np.log(r/l)*((p>=l)&(p<r))for l,r,w in ranges)
    assert min(q)>.46
    w=np.where(x[:,8]<.45,x[:,0],np.cbrt(x[:,0]))
    y[:,0]=hi*w
    t=hi/(q*(.45+1.65*w**2))
    return y,t
def test(pair,rep,nb,na,tag,level,rpt,rho,law):
    n=1<<level
    A=pair.a;B=pair.b
    seed=zlib.crc32(f'restrict_{rep}_{level}_{nb}_{na}_{tag}_{rpt}'.encode())
    rng=np.random.default_rng(seed)
    sampler=qmc.Sobol(9,seed=seed)
    x=sampler.random_base2(level+rpt).reshape(1<<rpt,n,9)
    s,k=pair.sky(.15)
    a=params(A,pair.da,s['ma'],na);b=params(B,pair.db,s['mb'],nb)
    factor=-b['beta']/a['beta']
    multiply=(a['host']/b['host'])**(2./3.)*abs(factor)
    cap=np.minimum.reduce([np.full(n,13.),13./multiply,.5*b['host'],.5*a['host']/multiply])
    hi=np.clip(np.log(cap)/LM,0.,1.)
    assert law=='high'
    matrix={r:Coupling(pair,r)for r in rho}
    cc=max(c.test(pair)for c in matrix.values())
    table={r:defaultdict(list)for r in rho}
    common=defaultdict(list);err=0.;same=0.
    for j,u in enumerate(x):
        rng.shuffle(u)
        z,dens=design(u,hi)
        m=draw(b,z,s['pi'],law);v=copy(b,a,z,s['pi'],m,factor)
        err=max(err,max(abs(m['mp']*multiply-v['mp'])))
        same=max(same,np.max(abs(v['par'][:,3:]*a['beta']+m['par'][:,3:]*b['beta'])))
        assert max(err,same)<1.e-6
        ok=dens>0.
        assert max(v['mp'][ok])<=13.000001 and max(m['mp'][ok])<=13.000001
        p=vector(a,v);q=vector(b,m)
        za,la=pointing(A,pair.x+p,pair.da['j'],pair.i)
        zb,lb=pointing(B,pair.y+q,pair.db['j'],pair.j)
        for r,C in matrix.items():
            t=table[r]
            zero=k+C.solve(pair.za,pair.zb)
            aa=k+la-pair.la+C.solve(za,pair.zb)
            bb=k+lb-pair.lb+C.solve(pair.za,zb)
            t['zero'].append(zero);t['A'].append(aa);t['B'].append(bb)
            if j==0:
                for i in (0,n-1):
                    alt=direct(A,B,pair.x[i]+p[i],pair.y[i],pair.da['j'][i],pair.db['j'][i],r,pair.i,pair.j)
                    cc=max(cc,abs(alt-(pair.la[i]+pair.lb[i]+aa[i]-k[i])))
                assert cc<1.e-5,cc
        Z=dict(mA=v['mp'],mB=m['mp'],P=m['par'][:,0]*Y,e=v['par'][:,1],alphaA=v['amp'],alphaB=m['amp'],
            guard=np.minimum(m['guard'],v['guard']),weight=dens,xP=z[:,1],xm=z[:,0]/np.maximum(hi,1.e-15),massmax=hi)
        for k0,w in Z.items():common[k0].append(w)
    f=records(common)
    weight=f['weight'];total=weight.sum();yes=weight>0
    lab=dict(tag=tag,component=nb,primary=na,rep=rep,seed=seed,level=level,rpt=rpt,n=len(weight),
      law=law,error=err,mirror=same,check=cc,posterior=pair.err,
      unitP=weight@f['xP']/total,unitm=weight@f['xm']/total,coverage=weight.mean(),reference=hi.mean())
    out=[];regions=[]
    for r in rho:
        score=records(table[r]);t={k0:v+np.log(np.maximum(1.e-120,weight))for k0,v in score.items()}
        for guard in (5.,8.):
            for lo in (0.,1.):
                ok=yes&(f['guard']>=guard)&(f['mA']>=lo)
                prior=weight[ok].sum()
                z=summary(t,{},ok,False)
                row=dict(**lab,rho=r,guard=guard,minimum=lo,prior=prior,accepted=ok.mean())
                for key,v in t.items():
                    l=logsumexp(v[ok])
                    z[key]=l-np.log(prior)
                    z[key+'_half']=logsumexp(v[:len(v)//2][ok[:len(v)//2]])-logsumexp(v[len(v)//2:][ok[len(v)//2:]])
                    h=np.argmax(np.where(ok,v,-np.inf))
                    for k0 in ('mA','mB','P','e','alphaA'):z[key+'_top_'+k0]=f[k0][h]
                out.append(dict(**row,**z))
                if lo>0. or guard>5.:continue
                for left,right in [(.5,10.),(10.,40.),(40.,60.),(60.,65.),(65.,80.),(80.,88.),(88.,100.),(100.,150.),(150.,300.)]:
                    mask=ok&(f['P']>=left)&(f['P']<right)
                    w=dict(**row,left=left,right=right,share=weight[mask].sum()/prior)
                    for key,v in t.items():w[key]=logsumexp(v[mask])-z[key]-np.log(prior)if np.any(mask)else -np.inf
                    regions.append(w)
        print(nb,na,rep,r,lab['coverage'],lab['reference'],out[-4]['A']-out[-4]['zero'],out[-4]['A_ess'],out[-4]['A_peak'],flush=True)
    path=WIN/tag;path.mkdir(exist_ok=True)
    name=f'{nb}_{na}_{rep}.csv'
    save(path/f'compare_{name}',out);save(path/f'parts_{name}',regions)
def main():
    tag,src,shape,lam,c1,c2,level,rpt,rhos=sys.argv[1:10]
    grid=list(product(map(int,c1.split(',')),map(int,c2.split(','))))
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(grid))
    arc=None if shape=='static'else empirical('a1',shape,float(lam))[0]
    pair=Pair(rep,N=1<<int(level),primary=arc,src=src)
    test(pair,rep,*grid[j],tag,int(level),int(rpt),list(map(float,rhos.split(','))),'high')
if __name__=='__main__':main()
