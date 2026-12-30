"""Pool the archival astrometry tests, retaining rare-state warnings."""
from plate_signal_view import *
from plate_signal_view import run as reduce_design
ALL=dict(sky23a=40,sky23b=32,sky30a=64,sky30b=32,sky33a=32,sky33b=32)
PERIOD=(35,70,100,150,175,200,235,300)
def data(tags,kind):
    return [r for s,k in tags.items()for r in rows0(kind,k,s)]
def aligned(x,ref):
    return [x[k]for k in ref.split()]
BASE='tag key kind vis law matched component primary'
def track(terms,raw,tags):
    g=data(tags,'support');p=data(tags,'peak')
    unique(g,BASE+' rep mode model')
    bymodel=by(g,BASE+' rep mode model')
    best=by(p,BASE+' rep mode model')
    assert len(g)*3==len(p)
    assert all(len(z)==3 for z in best.values())
    bundles=by(raw,MAIN+' method')
    checks=[]
    for z in terms:
        if float(z['guard'])!=5.:continue
        ids=tuple(aligned(z,MAIN+' method'))
        group=bundles[ids]
        assert len(group)==8 and all(n(r,'guard')==5. for r in group)
        for item in group:
            if item['key']=='w30'and item['primary']=='2':
                assert n(item,'training')==4 and abs(n(item,'normalization')-1.)<.01
        for k in models(z):
            y=[];major=[];w=masses(group,k)[1]
            for i,r in enumerate(group):
                ref=tuple(aligned(r,BASE+' rep')+[z['method'],k])
                a,=bymodel[ref]
                assert a['seed']==r['seed']and a['N']==r['N']
                assert abs(n(a,'ess')-n(r,k+'_ess'))<2.e-6 and abs(n(a,'big')-n(r,k+'_peak'))<1.e-8
                assert n(a,'original')<=n(a,'state')+1.e-6<=n(a,'ess')+2.e-6
                assert abs(sum(n(a,'p'+str(j))for j in PERIOD)-1.)<1.e-6
                winner=max(best[ref],key=lambda x:n(x,'weight'))
                assert abs(n(winner,'weight')-n(a,'big'))<1.e-7
                # The null is independent of the trial orbit. Identical
                # parent weights can recur across every trial block.
                # argpartition can return a different tied index.
                tied=sum(n(v,'weight')==n(winner,'weight')for v in best[ref])>1
                for j,col in [('period','pB'),('planet','planet'),('pA','pA'),('m','m')]:
                    if not (k=='null' and tied):assert abs(n(winner,col)-n(r,k+'_winner_'+j))<2.e-6,(r['seed'],k,j)
                y.append(a);major.append((w[i]*n(a,'big'),winner))
            y0=val(y,'original');q=np.sum(w*w/y0)
            x=dict(zip((MAIN+' method').split(),ids))
            u,b=max(major,key=lambda i:i[0])
            a=dict(**x,model=k,raw=z[k+'_ess'],original=1./q,worst=y0.min(),peak=max(w*val(y,'original_top')),
                peak_rep=max(val(y,'original_top')),largest_rep=w.max(),source_min=min(val(y,'groups')),
                largest_state=u,dominantP=n(b,'pA'),dominantB=n(b,'pB'),planet=n(b,'planet'),moon=n(b,'m'))
            if k=='null':
                for v in ('dominantP','dominantB','planet','moon'):a[v]=''
            low=.5
            for j in PERIOD:
                a['p'+str(j)]=w@val(y,'p'+str(j))
                if j==175:a['ratio161']=a['p175']/(np.log(j/low)/np.log(600.))
                low=j
            a['limited']=int(z[k+'_flag'] or a['worst']<100 or a['peak_rep']>.05)
            z[k+'_flag']=a['limited'];z[k+'_parents']=a['original'];z[k+'_largest_parent']=a['peak_rep']
            checks.append(a)
        for x,y,k in tests(z):
            z['flag_'+k]=max(z['flag_'+k],z[x+'_flag'],z[y+'_flag'])
    output('dual_support',checks)
def angles():
    sub={'guideAngles':32}
    design,moves,off,interval,raw=reduce_design(True,sub,'guide',False)
    a=data(sub,'aliases')
    b=data(sub,'dominant')
    t=data(sub,'training')
    unique(t,BASE+' rep step')
    assert len(a)==32*15 and len(t)==32*4 and len(b)==32*16
    st=by(raw,MAIN+' method')
    for r,objs in grouped(a,BASE+' rep'):
        assert len(objs)==15
        for k in ('frac_gn','fraction','frac_ref'):assert abs(sum(val(objs,k))-1.)<1.e-6
        assert int(sum(val(objs,'count')))==int(objs[0]['total'])
        assert max(abs(val(objs,'normalization')-1.))<.01 and max(val(objs,'cubic'))<.01
        assert min(val(objs,'N')*val(objs,'repeat'))==524288
    z=[]
    for lab,g in grouped(a,BASE+' left right'):
        assert len(g)==8
        for f,met in [('frac_ref','reference'),('frac_gn','Gaia')]:
            h=st[tuple(aligned(lab,BASE)+['5.0',met])]
            w=masses(h,'A')[1]
            assert [r['rep']for r in h]==[r['rep']for r in g]
            v=val(g,f)
            x=dict(**lab,method=met,weight=w@v,min=min(v),max=max(v),count=sum(val(g,'count')))
            if f=='frac_ref':
                x['ess']=x['weight']**2/max(np.sum(w*w*val(g,'sq')),1.e-200)
            z.append(x)
    assert len(design)==16
    for field,items in [('aliases',z),('models',design),('change',moves),('exposure',b),('training',t)]:
        output('guide_'+field,items)
def show(full):
    tags=ALL.copy()
    if not full:tags.pop('sky30b')
    design,moves,off,interval,raw=reduce_design(True,tags,'dual',False)
    assert len(design)==sum(tags.values()) and not off
    track(design,raw,tags)
    d=by(design,MAIN+' method')
    for a in moves:
        i=tuple(aligned(a,MAIN))
        for _,_,k in tests(a):
            a['flag_'+k]=max(d[i+(m,)][0]['flag_'+k]for m in ('Gaia',a['method']))
    for p,z in [('model',design),('change',moves),('interval',interval)]:
        output('dual_'+p,z)
if __name__=='__main__':
    if '--series' not in sys.argv:angles()
    if '--angles' not in sys.argv:show('--part'not in sys.argv)
