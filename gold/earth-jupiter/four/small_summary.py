"""Independent super-Earth occurrence tests with period and mass uncertainty caveats."""
from small import *
from rates import run,root,read
def at_one_percent(r):
    r=r.astype(float).ravel()
    k=round(len(r)*.01)
    cut=np.partition(r,[-k-1,-k])[-k-1:-k+1].mean()
    assert (r>cut).sum()==k
    return cut

def main(exact=False):
    prefix="small_equal_" if exact else "small_"
    comparisons=[]
    from calibrate import paired
    win=pd.read_csv('results/windows.csv',dtype={'name':str}).set_index('name')
    f=pd.read_table('../snowline/rv_feasibility/inputs/signals.tsv',dtype={'hostname':str})
    f=f[f.hostname.isin(win.index)&f.status.isin(['C','K'])]
    mm=read('mass.csv').set_index(['name','arm','j'])
    ext=pd.read_csv('results/flex.csv',dtype={'name':str}).set_index('name')
    obs=[[] for n in win.index]
    for h in f.itertuples():obs[win.index.get_loc(h.hostname)].append(h)
    tl=[];ol=[]
    for n in win.index:
        with np.load(sdir/(n+'.npz')) as data:
            tl.append(data['T']);ol.append(data['p'])
    T=np.array(tl);P=np.array(ol)
    controls,S,outer,pair=[1+np.where(truth==j)[0] for j in range(4)]
    test=[controls[199:],S,outer[199:],pair]
    results=[];tables=[];records=[];parents=[]
    for k,band in enumerate(bands):
        for l,arm in enumerate(arms):
            ps,ss=P[:,k,l,0].transpose(1,0,2)
            pb,sb=P[:,k,l,1].transpose(1,0,2)
            ts,tb=T[:,k].transpose(1,0,2)
            # Match the first-stage subtraction cut from small.py.
            cb=np.partition(sb[:,controls[:199]],-2,axis=1)[:,-2,None]
            ci=np.partition(ss[:,np.r_[controls[:199],outer[:199]]],-4,axis=1)[:,-4,None]
            fb=sb>cb;fi=ss>ci
            # Common two-stage operating point in addition to independent band gates.
            # Outer subtraction is always frozen at the pre-trained cut.
            single=np.r_[S[:150],test[2]]
            high=low=np.nan
            if exact:
                ri=ss/ci.astype(float)
                rb=sb/cb.astype(float)
                peak=np.maximum(ri,rb)
                high=at_one_percent(peak[:,test[0]])
                one=peak>high
                weaker=np.minimum(ri,rb)
                low=at_one_percent(np.where(one, weaker, 0)[:,single])
                two=one&(weaker>low)
                fi=(one&(ri>=rb))|two
                fb=(one&(ri<rb))|two
            spans=np.maximum(win.span.to_numpy(),4) if l>=2 else np.full(len(win),5.5)
            def hit(a,b,t):
                e=(np.abs(a/b-1)<.15)
                if band!='gap':e&=(np.abs(1/a-1/b)<.5/t)&(np.abs(a/b-1)<.02)
                return e
            recovered=(fi&hit(ps,ts,spans[:,None])).astype(int)+2*(fb&(abs(pb/tb-1)<.15)).astype(int)
            # Chance period matches by pairing blank and B-only peaks to independent test periods.
            falseS=(fi[:,test[0]]&hit(ps[:,test[0]],ts[:,S[:150]],spans[:,None]))
            falseSB=(fi[:,test[2]]&hit(ps[:,test[2]],ts[:,pair[:150]],spans[:,None]))
            jointchance=falseSB&fb[:,test[2]]&(abs(pb[:,test[2]]/tb[:,test[2]]-1)<.15)
            rr=recovered[:,pair]==3
            if l%2:
                paired(band,arm+'-'+arms[l-1],previous,rr,np.ones_like(rr),comparisons)
            previous=rr
            d=pd.DataFrame({'name':win.index,'case':band,'arm':arm,'cut_inner':ci[:,0],'cut_outer':cb[:,0],'high':high,'low':low,'n_pairchance':jointchance.sum(axis=1),
                            'P_inner':ps[:,0],'P_outer':pb[:,0],'inner':fi[:,0].astype(int),'outer':fb[:,0].astype(int),
                            'n_chanceS':falseS.sum(axis=1),'n_chanceSB':falseSB.sum(axis=1)})
            raw=fi.astype(int)+2*fb.astype(int)
            for i,ix in enumerate(test):
                for j in range(4):
                    d[f'c{i}{j}']=(recovered[:,ix]==j).sum(axis=1)
                    d[f'r{i}{j}']=(raw[:,ix]==j).sum(axis=1)
            z=[];unprojected=[]
            for i,name in enumerate(win.index):
                a=0;b=0;sflag=False
                for h in obs[i]:
                    if not target(h,band):continue
                    pp=h.per_med/md.yr
                    if h.axis_med>=4:
                        if fb[i,0] and abs(pb[i,0]/pp-1)<.15:b=max(b,mm.loc[(name,arm,h.pl_index),'pB'])
                    else:
                        minimum=h.mass_med*E
                        ok=fi[i,0] and hit(ps[i,0],pp,spans[i])
                        weight=np.sqrt(max(0,1-(minimum/10)**2))-np.sqrt(max(0,1-(minimum/2)**2))
                        if ok:a=1-(1-a)*(1-weight);sflag|=minimum>=2
                        parents.append([band,arm,name,h.pl_index,h.status,h.per_med,minimum,weight,int(ok)])
                z.append([(1-a)*(1-b),a*(1-b),(1-a)*b,a*b])
                unprojected.append([(1-sflag)*(1-b),int(sflag)*(1-b),(1-sflag)*b,int(sflag)*b])
            for j in range(4):d[f'se{j}']=np.array(z)[:,j];d[f'min{j}']=np.array(unprojected)[:,j]
            tables.append(d)
            r=dict(band=band,arm=arm,any_blank=(fi|fb)[:,test[0]].mean(),
                   pair_on_single=(fi&fb)[:,single].mean(),pair_chance=jointchance.mean(),inner_FPR=np.concatenate([fi[:,test[0]],fi[:,test[2]]],axis=1).mean(),
                   outer_FPR=fb[:,test[0]].mean(),outer_on_S=fb[:,S].mean(),inner_on_B=fi[:,test[2]].mean(),
                   blank_chance=falseS.mean(),B_chance=falseSB.mean(),solo=(recovered[:,S]==1).mean(),
                   S_in_pair=((recovered[:,pair]&1)>0).mean(),B_in_pair=((recovered[:,pair]&2)>0).mean(),
                   B_solo=(recovered[:,test[2]]==2).mean(),joint=(recovered[:,pair]==3).mean(),
                   joint_n=(recovered[:,pair]==3).sum(),S_obs=d.min1.sum()+d.min3.sum(),
                   B_obs=d.se2.sum()+d.se3.sum(),both_obs=d.se3.sum())
            results.append(r)
    pd.DataFrame(comparisons,columns='range comparison n before after gained lost change lo hi'.split()).to_csv(root/(prefix+'paired.csv'),index=False)
    pd.DataFrame(parents,columns='band arm name j status days msini weight hit'.split()).to_csv(root/(prefix+'catalogue.csv'),index=False)
    allrows=pd.concat(tables,ignore_index=True)
    allrows.to_csv(root/(prefix+'response.csv.gz'),index=False,compression={'method':'gzip','mtime':0})
    st=pd.DataFrame(results)
    st.to_csv(root/(prefix+'performance.csv'),index=False)
    print(st.round(5).to_string(index=False),flush=True)
    for (case,arm),d in allrows.groupby(['case','arm'],sort=False):
        records.extend(run(d,case,'se',order=17))
    df=pd.DataFrame(records)
    df.to_csv(root/(prefix+'rates.csv'),index=False)
    print(df[['case','arm','prior','Aonly','Bonly','AB','ess','R025','R50','R975','Pr_plus','p50','q50']].round(4).to_string(index=False))
if __name__=='__main__':
    main('--equal' in sys.argv)
