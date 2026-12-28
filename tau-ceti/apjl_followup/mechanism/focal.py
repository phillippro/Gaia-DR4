"""Detector-dependent structure after removing a free translation for every transit."""
from scans import *
from levels import central
from scipy.stats import spearmanr,rankdata
def joined(t,v,d):
    c=d.join(v[['sid','year','group','fov','row','g_ipd','nu','rate','zeta','peak','blend']],on='idx')
    c=c.join(t[['role','source_id','G','color','fold','band','img']],on='sid')
    c['unit']=10*c.row+c.af.astype(int)
    c['cell']=c.fov*100+c.unit
    assert c.unit.nunique()==62 and c.cell.nunique()==124
    return c
def sample_ccd(c,strict=False):
    q=c[(c.gate==4)&(((c.G<5)&c.sat)|((c.G>=6)&~c.sat))].copy()
    if strict:q=q[~q.blend&~q.peak&(q.af!=1)&~((q.row==3)&(q.af==9))].copy()
    q=q[q.groupby('idx').af.transform('size')>=5].copy()
    q['r']=q.al-q.groupby('idx').al.transform('mean')
    q['rmed']=q.al-q.groupby('idx').al.transform('median')
    assert q.groupby('idx').r.mean().abs().max()<1.e-6
    q['stage']=np.select([q.G<2.81,q.G<3.81,q.G<5],['very','range','edge_mid'],'dim')
    return q

def maptable(q,what='r'):
    # Give every star equal weight within each field and detector.
    s=q.groupby(['cell','unit','fov','row','af','sid'],as_index=False,observed=True)[what].median()
    a=s.groupby(['cell','unit','fov','row','af'],as_index=False,observed=True)[what].agg(['median','size'])
    a=a.set_index('cell')
    a['m']=a['median']-a.groupby(['fov','row'])['median'].transform('mean')
    return a
def vectorized_null(x,y,blocks,seed,B=5000):
    # Randomise only the mapping of AF strips within the same field and row.
    rng=np.random.default_rng(seed)
    u,v=rankdata(x),rankdata(y)
    u-=np.mean(u);v-=np.mean(v)
    denom=np.linalg.norm(u)*np.linalg.norm(v)
    obs=u@v/denom
    sim=np.zeros(B)
    for bb in np.unique(blocks):
        ix=np.where(blocks==bb)[0]
        sub=np.argsort(rng.uniform(size=(B,len(ix))),axis=1)
        sim+=(u[ix][sub]*v[ix]).sum(axis=1)/denom
    return obs,(np.sum(abs(sim)>=abs(obs))+1.)/(B+1)
def match(x,y,desc,sim=True):
    r=x[['row','fov','af','m','size']].join(y[['m','size']],rsuffix='2').dropna()
    x1=r.m.to_numpy();y1=r.m2.to_numpy()
    if len(r)<5:return dict(comparison=desc,cells=len(r))
    cors=spearmanr(x1,y1)[0]
    if sim:
        rho,p=vectorized_null(x1,y1,r.row.to_numpy()+r.fov.to_numpy()*10,283701)
        assert abs(rho-cors)<1e-10
    return dict(comparison=desc,cells=len(r),rho=cors,perm=p if sim else np.nan,typical=np.median(abs(x1)),typical2=np.median(abs(y1)),
                agreement=np.mean(x1*y1>0),min_stars=int(min(r['size'].min(),r['size2'].min())),
                q10_stars=int(min(r['size'].quantile(.1),r['size2'].quantile(.1))),
                median_stars=np.median(np.r_[r['size'],r['size2']]),rms=(np.mean(x1*x1))**.5)
def tests(c):
    tests=[];maps=[];predictions=[]
    for opt,what in [('main','r'),('strict','r'),('median','rmed')]:
        d=sample_ccd(c,opt=='strict')
        d=d[d.role!='case']
        for j,(name,q) in enumerate(list(d.groupby('stage'))+[('sub4',d[d.G<4]),('all5',d[d.G<5])]):
            m={}
            subsets=dict(both=np.ones(len(q),bool),A=(q.fold<=1),B=(q.fold>=2),early=(q.year<0),late=(q.year>=0),
                         A1=(q.fold<=1)&(q.year<0),B2=(q.fold>=2)&(q.year>=0))
            for key,p in subsets.items():
                a=maptable(q[p],what)
                m[key]=a
                maps.append(a.reset_index().assign(version=opt,stage=name,subset=key))
            def one(a,b,key):
                return dict(version=opt,stage=name,stars=q.sid.nunique(),nobs=len(q),ntrans=q.idx.nunique(),
                            **match(a,b,key,opt=='main'))
            for key,l,r in [('stars','A','B'),('time','early','late'),('independent','A1','B2')]:
                tests.append(one(m[l],m[r],key))
            first,second=[m['both'][m['both'].fov==k].set_index('unit') for k in [1,2]]
            tests.append(one(first,second,'fields'))
            tests.append(one(m['A'][m['A'].fov==1].set_index('unit'),m['B'][m['B'].fov==2].set_index('unit'),'A1_B2_fields'))
            if opt=='main':
                for key in ('A','B'):
                    mask=subsets[key];s=q[mask].copy();mtrain=m['B' if key=='A' else 'A']
                    same=s.cell.map(mtrain.m)
                    opposite=(s.unit+100*(3-s.fov)).map(mtrain.m)
                    if same.isna().any() or opposite.isna().any():continue
                    for tag,y in [('same',same),('opposite',opposite)]:
                        y=y-y.groupby(s.idx).transform('mean')
                        rec=pd.DataFrame(dict(sid=s.sid,prev=s.r**2,new=(s.r-y)**2,
                                               abs0=abs(s.r),abs1=abs(s.r-y))).groupby('sid').agg({'prev':'mean','new':'mean','abs0':'median','abs1':'median'}).reset_index()
                        rec=rec.assign(rgain=np.sqrt(rec.prev)-np.sqrt(rec.new),ag=rec.abs0-rec.abs1,stage=name,using=tag,part=key)
                        predictions.append(rec)
    save('detector_maps',pd.concat(maps,ignore_index=True))
    h=save('detector_tests',tests)
    r=save('detector_stars',pd.concat(predictions,ignore_index=True))
    p=save('detector_transfer',[dict(stage=a,using=b,gain=g,better=(x[g]>0).sum(),**central(x[g]))
                              for (a,b),x in r.groupby(['stage','using']) for g in ('rgain','ag')])
    print(h.query('version=="main"').pivot(index='stage',columns='comparison',values='rho').round(3))
    print(h.query('version=="main" and comparison=="stars"')[['stage','stars','nobs','ntrans','cells','perm','min_stars','typical','typical2','rms']].round(3))
    print(p.query('gain=="rgain"').round(2).to_string(index=False))

if __name__=='__main__':tests(joined(*read()))
