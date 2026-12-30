"""Six held-out dates. Predict orbital shifts conditional on observing
the same line-shape basis on those dates in an independent new reduction.
No measured velocity or line shape from the future enters this code.
Use a separate velocity, width and asymmetry zero point for the new data.
"""
from prospective import *
from profile_orbit import cases,STORE,tables,poly,projection,H
import sys,csv
def freeze(opt,rep,N,test=False):
    t,e,y,C=field('rawsegSpline');B=len(y)
    T,u,b,M,Q=tables(cases[opt][0]);a,G=poly(b,M,Q)
    assert np.max(abs(t[:B]-T))<1.e-6
    rng=np.random.default_rng(2356104+103*rep+sum(map(ord,opt)))
    rows=[];product={'dates':t[B:],'names':names,'n':N}
    for sat in (0,1):
        paths=[];z=[]
        for j in (2*sat,2*sat+1):
            for k,law in enumerate(names):
                if test and k!=0:continue
                key='%s_%s_%d_%d'%(opt,law,j,rep)
                s,=csv.DictReader(open(H/('orbit_'+key+'.csv')))
                paths.append((j,k,key));z.append(float(s['logZ']))
        w=np.exp(np.array(z)-logsumexp(z))
        product['z%d'%sat]=logsumexp(z)-np.log(len(z))
        ct=np.diff(np.r_[0,np.floor(np.cumsum(w)*N+rng.uniform()).astype(int)])
        assert sum(ct)==N
        blocks=[]
        for (j,k,key),n,p in zip(paths,ct,w):
            row=dict(case=opt,rep=rep,sat=sat,j=j,law=names[k],prob=p,n=n)
            if not n:
                rows.append(row);continue
            with np.load(STORE/(key+'.npz'),allow_pickle=False) as f:
                weights=f['w'];J=rng.choice(len(weights),n,p=weights)
                pars={lab:q for lab,q in zip(f['fields'],f['y'][J].T)}
            maxerr=0.
            for start in range(0,n,512):
                sl=slice(start,start+512)
                post={q:value[sl] for q,value in pars.items()}
                v,o=post['slopeEven'],post['slopeOdd']
                basis=np.column_stack([np.ones(len(v)),v,o,v*v,v*o,o*o])
                mu=basis[:,:3]@a.T
                V=(basis@G.reshape(-1,6).T).reshape(-1,B,B)
                xx,cc=projection(b,M,Q,[v[0],o[0]])
                assert max(abs(xx-mu[0]))<1.e-7 and np.max(abs(cc-V[0]))<1.e-7
                out,err,check=compute(opt,names[k],sat,(t,e,mu,V),post,test)
                maxerr=max(maxerr,err,check)
                L=np.linalg.cholesky(out['cov'])
                ii,jj=np.tril_indices(6)
                blocks.append(dict(mean=out['mean'],L=L[:,ii,jj],P=out['P'],K=out['K'],
                    orbit=out['orbit'],jitter=out['jitter'],even=v,odd=o,model=v*0+j,law=v*0+k))
            row['maxerror']=maxerr;rows.append(row)
        for lab in blocks[0]:
            product[lab+str(sat)]=np.concatenate([o[lab] for o in blocks]).astype('f4')
        print(opt,rep,sat,N,product['z%d'%sat],max(r.get('maxerror',0) for r in rows),flush=True)
    out=H/('forecast_%s_%d'%(opt,rep))
    if not test:
        save(out.name.replace('forecast_','profiles/forecast_')+'.csv',rows)
        np.savez_compressed(out.with_suffix('.npz'),**product)
if __name__=='__main__':
    freeze(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),len(sys.argv)>4 and sys.argv[4]=='test')
