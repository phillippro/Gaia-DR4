"""Check evidence in the noise and stability variants by overlap of full fits.
The auxiliary uniforms are fresh prior draws. The two endpoints need not
share the same posterior-optimized chart, but all coordinates other than
the added orbit and the wider state must refer to the same noise priors.
"""
from ratio import *
from cases import case_data
from era import setup0
def cases():
    # name, target, datasets specified per case, directories indexed by M number.
    rows=[]
    for label,prefix,hd,left,n,tag in [
        ('season','scale','206893',0,5,'usual'),('order6','scale','206893',8,4,'order6'),
        ('season','scale','190406',12,4,'usual'),('season','scale','72946',16,4,'usual'),('season','scale','4747',20,4,'usual'),
        ('outlier','robust','206893',0,5,''),('outlier','robust','4747',7,4,''),('outlier','robust','190406',11,4,''),
        ('outlier','robust','72946',15,4,'')]:
        rows.append((label,hd,tag,[prefix+'%02d'%(left+j) for j in range(n)]))
    for label,t,ds in [
        ('restricted',0.,['main','hill00','hill01','hill02']),
        ('restricted22',59802.384,['inflate59802','hill08','hill09']),
        ('restricted23',60146.341,['inflate60146','hill10','hill11']),
        ('restrictedboth','bothwide',['era05','era06','era06']),
        ('usual22',59802.384,['inflate59802']*3),('usual23',60146.341,['inflate60146']*3),
        ('usualboth','bothwide',['era05']*3)]:
        rows.append((label,'4747',t,ds))
    rows.append(('supplement','13724',0.,['supplement']*5))
    return rows
def check(i,n=8192,reps=6):
    label,k,tag,dirs=cases()[i]
    typ=os.environ.get('BD_LINKS')
    if i<9:
        assert typ=='flex'
        if tag:
            from hierarchy import setup1
            data=setup1(k,tag)
        else:data=config(k)
    else:
        assert typ=='hill'
        data=setup0(k,tag) if isinstance(tag,str) else case_data(k,'',tag)
    m=Model(k,data=data)
    if k=='4747' and (i<9 or label.startswith('restricted')):
        lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None;lib.set_hill(m.ptr,.40)
    records=[list(list_results(k,j,[d])) for j,d in enumerate(dirs)]
    assert min(map(len,records))>=1
    out=[];pars=[]
    for rep in range(max(map(len,records))):
        z={};draw={};target={}
        rng=np.random.default_rng(520317+10*i+rep)
        for j,rs in enumerate(records):
            f,d=rs[rep%len(rs)]
            with np.load(f) as a:
                B=Posterior(m,HOSTS[j],scale=d['scale'],preset=d['preset'],chart=a['chart'])
                target[j]=B
                w=probability(a['lw'])
                ind=resamp(w,n,rng)
                U=a['u'][ind];L,X=B.batch(U,True)
                np.testing.assert_allclose(X,a['x'][ind],rtol=1.e-8,atol=1.e-6)
                # The normalized log(weights) can be copied to the wrong
                # model without changing dimensions. Compare the raw target too.
                lw=a['logwt'];ll=a['logl']
                keep=np.isfinite(lw)&(lw-logsumexp(lw)>-70.)
                assert keep.sum()==len(w)
                np.testing.assert_allclose(L,ll[keep][ind],rtol=1.e-8,atol=1.e-5)
                z[j]=d['logz'];draw[j]=U,L
                if j:
                    for u,hd in enumerate(HOSTS[j]):
                        a1=orbit_values(a['x'],a['meta'],HOSTS[j],m.nw,u)
                        r=dict(hd=k,noise=label,rep=rep,model=j,folder=dirs[j],seed=d['seed'],side=hd,loc=u,z=z[j],ess=ess(w))
                        for key in ('m','K','alpha','e','p'):
                            for q,val in zip(['16','50','84','95'],quant(a1[key],w,[.16,.50,.84,.95])):r[key+q]=val
                        r['apocentre']=w@(a1['apo']<=a1['limit'])
                        pars.append(r)
        for lo,hi,pos in EDGES:
            if hi not in draw:continue
            V,A=draw[lo];U,B=draw[hi]
            pq=np.concatenate([target[hi].batch(insert(V,rng.random((n,7)),pos,m.nw))-A for _ in range(reps)])
            qp=B-target[lo].batch(drop(U,pos,m.nw))
            if hi==4:qp=np.r_[qp,B-target[lo].batch(drop(U,0,m.nw))]
            v,ol=ratio(pq,qp)
            costs=[ratio(r,s)[0] for r,s in zip(np.array_split(pq,8),np.array_split(qp,8))]
            out.append(dict(hd=k,noise=label,rep=rep,lo=lo,hi=hi,n=n,mult=reps,ln_ratio=v,nested=z[hi]-z[lo],
                    overlap=ol,chunk_se=np.std(costs,ddof=1)/np.sqrt(8.),min_pq=np.mean(np.isfinite(pq))))
            print(label,k,rep,lo,hi,round(v,3),round(z[hi]-z[lo],3),round(ol,4),flush=True)
    write('altbar_%02d'%i,out);write('altpar_%02d'%i,pars)
if __name__=='__main__':check(*map(int,sys.argv[1:]))

