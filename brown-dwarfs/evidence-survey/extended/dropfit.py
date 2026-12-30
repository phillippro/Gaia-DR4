"""Fresh full likelihood fits with Gaia visits removed by transit ID.
No reweighting by a reciprocal likelihood in this calculation."""
import anchor_regions as ar
from anchor_regions import *
import influence as infl
full=ll.scans
key='hd107692'
h0=Anchored(key,0)
_,_,subsets,info=infl.partition(h0)
masks={r['mask']:set(r['transits'].split()) for r in info}
for i in [149,150]:masks['b'+str(i)]={h0.attrs[i]['transit_id']}
masks['g23alone']=masks['p23']-masks['b148']
assert masks['b148']=={'94088766601568292'} and len(masks['p23'])==3
def reduced(k,tags):
    if 'good' in tags or 'pure' in tags:
        assert k==key and not ('good' in tags and 'pure' in tags)
        return full(k+('good' if 'good' in tags else 'pure'),tags)
    rows,attrs,cm=full(k,tags)
    cuts=set()
    for tag in tags:
        if tag.startswith('cut'):cuts.update(masks[tag[3:]])
    if not cuts:return rows,attrs,cm
    assert k==key and .02<cm<.08
    sel=np.array([r['transit_id'] not in cuts for r in attrs])
    assert (~sel).sum()>0
    # When one observation in a pair was excluded, its partner is a
    # single datum. Keep every other variance and correlation identical.
    for j,v in enumerate(rows):
        if v[9] and not sel[j-1]:v[9]=0
    take=np.where(sel)[0]
    return [rows[i] for i in take],[attrs[i] for i in take],cm
ll.scans=reduced
folder=HERE/'dropfits';src=arch.parent/'dropfits'
sr.S=folder;mp.out=folder/'profiles';sr.Likelihood=Anchored
def verify(c):
    tags=parse(c)[1]
    test=[s[3:] for s in tags if s.startswith('cut')]
    idx=[j for j,v in enumerate(h0.attrs) if any(v['transit_id'] in masks[t] for t in test)]
    h=Anchored(c,2)
    base=Anchored('-'.join(s for s in c.split('-') if not s.startswith('cut')),2)
    sel=[r for r in range(base.nGaia) if base.attrs[r]['transit_id'] not in {h0.attrs[k]['transit_id'] for k in idx}]
    v=infl.sub(base,np.setdiff1d(np.arange(base.nGaia),sel))
    np.testing.assert_array_equal(v.data,h.data)
    np.testing.assert_array_equal(v.cols,h.cols)
    assert h.nGaia==len(sel)
    rng=np.random.default_rng(148);maxerr=0.
    for i in range(5):
        q,p,o=h.get(rng.uniform(.03,.97,h.dim))
        maxerr=max(maxerr,abs(q-reference(v,p)[-1]))
    assert maxerr<5.e-6
    return dict(case=c,nremoved=len(idx),kept=h.nGaia,paired=sum(h.data[:,9]),draws=5,worst=maxerr)
def main():
    cases=sys.argv[2].split(',');act=sys.argv[1]
    if act=='check':
        res=[verify(c) for c in cases]
        write(HERE/sys.argv[3],res);print(len(res),max(z['worst'] for z in res));return
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    nj=int(sys.argv[5]);r,a=divmod(i//nj,len(cases));c=cases[a];j=i%nj
    r+=int(sys.argv[6]);n=int(sys.argv[3]);b=int(sys.argv[4])
    sr.ROOT=src
    if act in ('low','all','est'):
        if act=='all':j+=2
        sr.one(c,j,r,n)
        if act=='est' or j>1:return
    if act in ('prof','low'):
        mp.run(c,r,j,b,'d'+str(b),base_rep=r)
    elif act=='direct':
        sr.ROOT=src.parent/'dropdirect'
        sr.S=dr.S=folder/'direct'
        dr.root_old=src
        dr.run(c,'fourfive',j+2,r,n,b,False)
    elif act=='bridge':sr.bridge(c,r,b)
    else:raise ValueError(act)
if __name__=='__main__':main()
