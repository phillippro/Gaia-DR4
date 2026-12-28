"""Use disjoint noise-only and single-planet trials for two false-alarm criteria."""
from injections import *
import pandas as pd
from scipy.stats import binomtest
dest=Path('four/results')
w=pd.read_csv('results/windows.csv',dtype={'name':str}).set_index('name')
bv=pd.read_csv('data/early_bright.csv',dtype={'name':str}).set_index('name').loc[w.index,'BV']
w['bv']=bv
w['pc']=1000/w.plx
null,A,B,AB,JS,J=[np.where(state==i)[0] for i in range(6)]
train0=null[:799];test0=null[799:]
train1=np.r_[A[:300],B[:299]];test1=np.r_[A[300:],B[300:]]
astate=[test0,A[300:],B[300:],AB,JS,J]
def threshold(values,k):
    return np.partition(values,-k,axis=1)[:,-k][:,None]
def decisions(out,alpha,gate,exact=False):
    p1,p2,s1,s2=out.transpose(2,0,1)
    t1=threshold(s1[:,train0],int(round(800*alpha)))
    if exact:
        # Secondary comparison on the empirical ROC. The held-out sets used
        # here set the operating point, not an independent FPR validation.
        r=(s1[:,test0]/t1.astype(float)).ravel()
        k=round(alpha*r.size)
        t1=t1.astype(float)*np.partition(r,[-k-1,-k])[-k-1:-k+1].mean(dtype=float)
    first=s1>t1
    # Normalize residual peak by primary power to reduce eccentric harmonics.
    r2=s2/(1+s1/50.) if gate=="ratio" else s2
    t2=threshold(np.where(first[:,train1],r2[:,train1],0),int(round(600*alpha)))
    if exact:
        t2=np.where(t2>0,t2,np.median(t2))
        r=np.where(first[:,test1],r2[:,test1]/t2.astype(float),0).ravel()
        k=round(alpha*r.size)
        t2=t2.astype(float)*np.partition(r,[-k-1,-k])[-k-1:-k+1].mean(dtype=float)
    second=first&((r2>t2) if gate else (s2>t1))
    return first,second,t1[:,0],t2[:,0]
def match(out,t,first,second,tol=.15):
    p1,p2=out[:,:,0],out[:,:,1];a,b=t[:,:,0,0],t[:,:,1,0]
    xx=abs(p1/a-1);xy=abs(p1/b-1)
    ax=first&(xx<tol);bx=first&(xy<tol)
    ay=second&(abs(p2/a-1)<tol);by=second&(abs(p2/b-1)<tol)
    A=ay|ax;B=by|bx
    both=(ax&by)|(ay&bx)
    mask=A&B&~both
    A[mask]=(np.minimum(xx,abs(p2/a-1))<=np.minimum(xy,abs(p2/b-1)))[mask]
    B[mask]=~A[mask]
    return A.astype('i1')+2*B.astype('i1')
def classmask(out,first,second,masses):
    ids=np.zeros(len(w),int)
    for h,tab in masses.groupby('name',sort=False):
        j=w.index.get_loc(h)
        z=tab.period_CLS.to_numpy()
        e=abs(out[j,0,:2,None]/z-1)
        valid=(e<.15)&np.array([first[j,0],second[j,0]])[:,None]
        if len(z)==2 and ((valid[0,0] and valid[1,1]) or (valid[1,0] and valid[0,1])):ids[j]=3
        elif valid.any():ids[j]=1<<(np.where(valid,e,np.inf).argmin()%len(z))
    return ids
def paired(tag,arm,X,Y,subset,records):
    # Paired resampling of stars keeps all injections on a schedule together.
    d=Y.astype(float)-X.astype(float)
    di=(d*subset).sum(axis=1);ni=subset.sum(axis=1)
    weights=np.random.default_rng(100).multinomial(len(w),np.full(len(w),1/len(w)),size=5000)
    boot=weights@di/(weights@ni)
    lo,hi=np.quantile(boot,[.025,.975])
    records.append([tag,arm,int(ni.sum()),int((X&subset).sum()),int((Y&subset).sum()),int(((d>0)&subset).sum()),int(((d<0)&subset).sum()),di.sum()/ni.sum(),lo,hi])
def run():
    items=[];truth=[];new=[]
    for name in w.index:
        with np.load(cache/(name+'.npz')) as f:
            items.append(f['peaks']);truth.append(f['truth'])
        new.append(np.load('four/refined/'+name+'.npy'))
    out=np.stack(items,axis=1);T=np.array(truth)
    del items,truth
    new=np.stack(new,axis=1)
    mm=pd.read_csv(dest/'mass.csv',dtype={'name':str})
    ll=pd.read_csv(dest/'label.csv',dtype={'name':str}).set_index(['name','arm','matchmask'])
    flex=pd.read_csv('results/flex.csv',dtype={'name':str}).set_index('name')
    tests=[];records=[];pr=[];matches=[]
    for label,alpha,gate in [('main',.01,True),('exact',.01,True),('strict',.005,True),('loose',.02,True),('ratio',.01,'ratio'),('noise_only',.01,False)]:
        both=[];specific=[];singles=[];solars=[]
        for j,arm in enumerate(arms):
            o=out[j].copy()
            if gate is True:o[:,:,3]=new[j]
            f,s,t1,t2=decisions(o,alpha,gate,label=="exact")
            hits=match(o,T,f,s)
            H=hits[:,AB]
            both.append(H==3)
            singles.append(hits[:,astate[2]]==2)
            solars.append(hits[:,J]==1)
            b=bv.to_numpy()
            m=mm[mm.arm==arm]
            mask=classmask(o,f,s,m)
            nreal=(w.cat==0).to_numpy()
            r=dict(case=label,arm=arm,alpha=alpha,null_fpr=f[:,test0].mean(),null_pair=s[:,test0].mean(),
               single_pair=s[:,test1].mean(),A_pair=s[:,astate[1]].mean(),B_pair=s[:,astate[2]].mean(),
               A_rec=(hits[:,astate[1]]==1).mean(),B_rec=(hits[:,astate[2]]==2).mean(),
               A_inAB=((H&1)>0).mean(),B_inAB=((H&2)>0).mean(),both=(H==3).mean(),any=(H>0).mean(),
               pair_n=(H==3).sum(),JS_J=((hits[:,JS]&1)>0).mean(),JS_both=(hits[:,JS]==3).mean(),J_only=solars[-1].mean(),
               raw=int(f[:,0].sum()),raw_pair=int(s[:,0].sum()),noCLS_trigger=f[nreal,0].sum(),
               noCLS_pair=s[nreal,0].sum(),real_pairs=(mask==3).sum(),real_signals=(mask>0).sum()+(mask==3).sum(),
               t1med=np.median(t1),t2med=np.median(t2),zero_t2=(t2==0).sum())
            tests.append(r)
            data=pd.DataFrame({'name':w.index,'case':label,'arm':arm,'t1':t1,'t2':t2,
                               'p1':o[:,0,0],'p2':o[:,0,1],'s1':o[:,0,2],'s2':o[:,0,3],
                               'first':f[:,0].astype(int),'second':s[:,0].astype(int),'mask':mask,
                               'n0':f[:,test0].sum(axis=1),'n1':s[:,test1].sum(axis=1)})
            for i,ix in enumerate(astate):
                for k in range(4):data[f'c{i}{k}']=(hits[:,ix]==k).sum(axis=1)
            # Complementary forecast without a truth oracle: map both accepted
            # peaks to the pre-defined semimajor-axis bins including false aliases.
            a=(w.M.to_numpy()[:,None,None]*o[:,:,:2]**2)**(1/3)
            flags=np.stack([f,s],axis=-1)
            raw=(flags&(a>=1)&(a<4)).any(axis=-1).astype(int)+2*(flags&(a>=4)&(a<8)).any(axis=-1)
            for i,ix in enumerate(astate[:4]):
                for k in range(4):data[f'r{i}{k}']=(raw[:,ix]==k).sum(axis=1)
            data["raw_state"]=raw[:,0]
            z=np.zeros((len(w),4));z[:,0]=1
            for i in np.where(mask>0)[0]:
                name=w.index[i]
                z[i]=ll.loc[(name,arm,mask[i])].to_numpy()
            for k in range(4):data[f'y{k}']=z[:,k]
            # Sensitivity to a common external mass/axis adjudication for all arms.
            common=z.copy()
            for i in np.where(mask>0)[0]:
                name=w.index[i]
                common[i]=ll.loc[(name,'HGR',mask[i])].to_numpy()
                if name in flex.index:
                    e=flex.loc[name].to_numpy()
                    if w.cat.iloc[i]==1 or mask[i]==3:common[i]=e
                    elif mask[i]==1:common[i]=[0,1,0,0]
                    elif mask[i]==2:common[i]=[1-e[3],0,e[3],0]
            for k in range(4):data[f'ext{k}']=common[:,k]
            records.append(data)
        if label in ['main','exact']:
            for j in [0,2]:
                comp=arms[j+1]+'-'+arms[j] if label=='main' else 'exact_'+arms[j+1]+'-'+arms[j]
                a=T[:,AB,1,1];mass=T[:,AB,1,2]
                for key,sel in [('all',a>0),('a4_5',a<5),('a5_6',(a>=5)&(a<6)),('a6_8',a>=6),('near',np.broadcast_to((w.pc<=30).to_numpy()[:,None],a.shape)),('far',np.broadcast_to((w.pc>30).to_numpy()[:,None],a.shape)),('subJ',mass<1),('superJ',mass>=1)]:
                    paired(key,comp,both[j],both[j+1],sel,pr)
                for k,arr in [('B_only',singles),('J_only',solars)]:
                    paired(k,comp,arr[j],arr[j+1],np.ones_like(arr[j]),pr)
    tab=pd.concat(records,ignore_index=True)
    tab.to_csv(dest/'response.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    d=pd.DataFrame(tests)
    d.to_csv(dest/'performance.csv',index=False)
    pd.DataFrame(pr,columns='range comparison n before after gained lost change lo hi'.split()).to_csv(dest/'paired.csv',index=False)
    print(d.round(5).to_string(index=False))
    print(tab[(tab['case']=='main')&(tab['mask']==3)][['arm','name','y3','ext3']])
if __name__=='__main__':run()
