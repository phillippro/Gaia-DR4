"""Score a real, unmodified Gaia field. Reads 0.4 SB.json.gz format. No labels or injected inputs."""
from bench import make_scores,Pcols,Scols
from peaks import M,V,E,R,np,pd,mp,time,gate,version4,expand,array,fields,labels,add_native,build,checklock,Path,argparse
import search as old
def work(t):
    k,sid,p,clean=t
    a=array(data[str(sid)])
    z=expand(a,a[:,4][None,:],np.array([p]),np.array([clean]))
    return z[0]
def run(path,out,jobs):
    global data
    assert old.gaiamock.__version__=='1.1.0'
    checklock()
    data=old.loadobs(path)
    with mp.get_context('fork').Pool(jobs,initializer=old.prepare) as pool:
        results=list(pool.imap(old.process,data.values(),chunksize=3))
    eligible=[a for a in results if a[1] is not None]
    if not eligible:raise ValueError('No usable G < 16 source')
    meta,feat,orig=map(pd.DataFrame,zip(*eligible))
    x=add_native(feat,orig)
    for c in x:
        if c not in ('f_mp','f_ml4','o_oo_period','f_a_period','f_b_period'):x[c]=x[c].astype('float32')
    y=version4(x)
    ix=np.flatnonzero(gate(x,y))
    tasks=[(i,meta.source_id.iat[i],y.hy_period.iat[i],int(y.r_clean.iat[i]>y.r_raw.iat[i])) for i in ix]
    build()
    z=np.empty((len(ix),len(labels),len(fields)),dtype=float)
    if tasks:
        with mp.get_context('fork').Pool(jobs) as pool:
            z[:]=list(pool.imap(work,tasks,chunksize=5))
    pred,p,scores=make_scores(x,ix,z.astype(np.float32),z[:,:,0])
    v=pd.concat([meta,pred,pd.DataFrame(p,columns=Pcols),pd.DataFrame(scores,columns=Scols)],axis=1)
    assert len(v)==v.source_id.nunique()
    v['v4_vs_v5_agree']=((v.v5_period/v.v4_period-1).abs()<.05)&v.v5_deploy&v.v4_deploy
    out.parent.mkdir(exist_ok=True,parents=True)
    v.sort_values(['v5_deploy','v5'],ascending=False).to_csv(out,index=False)
    pd.DataFrame([a[0] for a in results if a[1] is None],columns=['source_id','G','n','region']).to_csv(out.with_name(out.stem+'_skipped.csv'),index=False)
    print('Real sources, selected and overlap',len(v),v.v5_deploy.sum(),v.v4_deploy.sum(),v.oo.sum())
    print(v.groupby(['v5_deploy','v4_deploy','oo']).size())
    print('Among jointly selected, periods within 5%',v.v4_vs_v5_agree.sum(),(v.v4_deploy&v.v5_deploy).sum())
    print('Numerical issues',v.oo_error.fillna('').ne('').sum())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--data',type=Path,default=E/'field/SB.json.gz')
    p.add_argument('--out',type=Path,default=M/'observed.csv')
    p.add_argument('--jobs',type=int,default=4)
    a=p.parse_args();run(a.data,a.out,a.jobs)
