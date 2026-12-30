"""Apply full interacting trajectories to disjoint conditional period integrals."""
from nbody import *
from bands import edges
def part(i,n):
    j=2+i//10;ind=i%10;folder='period%02d'%ind;k='206893'
    row,raw=dynamic(k,j,folder,n,781376+i,[folder])
    X,M,w,z,Z,E=load(k,j,[folder],minruns=2)
    vol=np.log(edges[ind+1]/edges[ind])/np.log(100.)
    ix=raw['ix'];x=X[ix].copy();x[raw['shift'],:16]+=raw['delta']
    h=HOSTS[j];m=Model(k)
    # Account for any change in the inferred total masses after translation.
    _,meta=m.batch(x,h);prop=orbit_values(x,meta,h,m.nw,h.index('B'))
    p=prop['p'];v=probability(raw['lw']);ok=v>0
    assert (p[ok]>=edges[ind]-.00001).all() and (p[ok]<=edges[ind+1]+.00001).all()
    row.update(vol=vol,lo=edges[ind],hi=edges[ind+1],real1=Z[0],real2=Z[1])
    out=O/'nbody';out.mkdir(exist_ok=True,parents=True)
    tag='segments_direct_%02d'%i
    np.savez_compressed(out/(tag+'.npz'),**raw)
    write(tag,[row])
    np.savez_compressed(out/(tag+'_stats.npz'),**{a:b[ok] for a,b in prop.items()},w=v[ok])
def summary():
    rows=[];out=[]
    for j in [2,3]:
        stats=[]
        for ind in range(10):
            tag='segments_direct_%02d'%(10*(j-2)+ind)
            r=read(tag)[0];rows.append(r)
            with np.load(O/'nbody'/(tag+'_stats.npz')) as u:stats.append(dict(u))
        samples={a:np.concatenate([r[a] for r in stats]) for a in stats[0]}
        z=np.array([float(r['logz'])+np.log(float(r['vol'])) for r in rows[-10:]])
        frac=probability(z);ln=logsumexp(z)
        for r,t in zip(rows[-10:],frac):r['probability']=t
        w=np.concatenate([t*b['w'] for t,b in zip(frac,stats)])
        p=samples['p'];assert np.isclose(w.sum(),1.)
        assert np.isclose(w@((p>=470)&(p<540)),frac[7])
        r=dict(hd=206893,model=j,logz=ln,ess=ess(w),min_ess=min(float(s['ess']) for s in rows[-10:]),
           max_weight=max(w),p470_540=frac[7],near277=w@(abs(p/277.59-1)<.05),
           apocentre=w@(samples['apo']<=samples['limit']))
        for a in ['p','m','K','alpha','e','q','i']:
            for lab,b in zip(['16','50','84'],quant(samples[a],w,[.16,.5,.84])):r[a+lab]=b
        for lab in ('real1','real2'):
            v=[float(t[lab])+float(t['delta'])+np.log(float(t['vol'])) for t in rows[-10:]]
            r['lnz_'+lab]=logsumexp(v);r['peak_'+lab]=probability(v)[7]
        out.append(r)
    write('segments_ias15',rows);write('ias15_summary',out);print(out)
if __name__=='__main__':
    if sys.argv[1]=='summary':summary()
    else:part(*map(int,sys.argv[1:]))

