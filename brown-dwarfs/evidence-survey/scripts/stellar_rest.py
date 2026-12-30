"""Partition an existing importance integral into log-period windows and complement.

Count every originally proposed orbit in the denominator, including zero
weight and outside-window draws. Report contributions on the original
scale with the same instrument baseline as in the unpartitioned integral.
"""
from stellar_bands import *
from scipy.special import logsumexp

def split(name,bands0):
    table=read('rvq_rate_'+name)
    by={(r['link'],r['label']):r for r in table}
    rec=table[0]
    with np.load(O/'rvq'/(name+'.npz')) as f:
        T,S,Q,labels=(f[v] for v in ('sample','sets','base','labels'))
    labels=list(labels);N=len(T)
    cuts={};tot=np.zeros(N,int)
    y=np.exp(T[:,0])
    for b in bands0:
        key,case,lo,hi=bands[b]
        if (key,case)!=(rec['key'],rec['case']):continue
        cuts[b]=ck=(y>=lo)&(y<hi);tot+=ck
    assert max(tot)<=1 and cuts
    cuts['rest']=tot==0
    out=[];peak=[]
    for j,edge in enumerate(['A0','AB_B']):
        for h,label in enumerate(labels):
            r=by[edge,label]
            den=logsumexp(Q[j,:,h])-np.log(N)
            assert abs(float(r['denominator'])-den)<1.e-8
            common={c:r[c] for c in ('key','case','hd','tag','seed','rep','src','n','link','label')}
            v=T[:,9+j*len(labels)+h]
            z=0.
            for b,sel in cuts.items():
                ids=np.flatnonzero(sel)
                val=v[ids]
                norm=logsumexp(val)
                bf=np.exp(norm-np.log(N)-den);z+=bf
                ans=dict(common,band=b,proposals=len(ids),finite=sum(np.isfinite(val)),ln_base=den,
                         bf=bf,share=bf/float(r['bf']))
                if np.isfinite(norm):
                    w=probability(val);par=np.bincount(S[j,ids],weights=w)
                    i=ids[w.argmax()]
                    ans.update(ess=ess(w),peak=w.max(),parent_ess=ess(par),parent_peak=par.max(),
                        top_P=y[i],top_m=np.exp(T[i,1]),top_e=T[i,2],
                        drop=bf*(1.-w.max())*N/(N-1),
                        p50=quant(y[ids],w,[.5])[0])
                    if b=='rest':
                        for rank,k in enumerate(np.argsort(-w)[:10],1):
                            i=ids[k]
                            peak.append(dict(common,rank=rank,P=y[i],m=np.exp(T[i,1]),e=T[i,2],
                                weight=w[k],parent=S[j,i],contribution=bf*w[k]))
                out.append(ans)
            np.testing.assert_allclose(z,float(r['bf']),rtol=3.e-10,atol=1.e-12)
            print(name,edge,label,z,bf,ans.get('ess'),ans.get('top_P'),flush=True)
    return out,peak

if __name__=='__main__':
    tag=sys.argv[1];k=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    bands0=sorted(sys.argv[2].split(','))
    ns=int(sys.argv[3])
    used=set((bands[b][0],bands[b][1]) for b in bands0)
    files=[]
    for p in sorted((O/'rvq').glob('*.npz')):
        if 'test' in p.name:continue
        r=read('rvq_rate_'+p.stem)[0]
        if (r['key'],r['case']) in used:files.append(p.stem)
    rows=[];peaks=[]
    for f in files[k::ns]:
        a,b=split(f,bands0)
        rows.extend(a);peaks.extend(b)
    write('abrest_'+tag+'_'+str(k),rows)
    write('abtop_'+tag+'_'+str(k),peaks)
