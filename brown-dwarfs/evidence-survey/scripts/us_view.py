"""USco 1610-1913. Keep physical growth, direction tests and sensitivity separate."""
from robust_summary import *
from statistics import mean,stdev
from collections import Counter
A='cold/ao/';U=A+'upper/'
def intavg(g,k):
    w=floats(g,k)
    assert len(w)==len(g)
    return lse(w)-log(len(g))
def labels(k,v):return dict(zip(k.split(),v))
def ave(g,names):return {k:mean(floats(g,k)) for k in names.split()if floats(g,k)}
def intervals(g,names):
    return ave(g,' '.join(k+j for k in names.split()for j in ('05','16','50','84','95')))
def se(v):return stdev(v)/sqrt(len(v))
def counts(g,n):
    assert len(g)==len(set(r['rep']for r in g))==n,len(g)
def images():
    frames=read(A+'us_frames.csv');assert len(frames)==256
    t=read(A+'us_series.csv')
    assert sum(int(r['n'])for r in t if r['model']=='native')==32
    out=[]
    for r in t:
        keep='model date band n npos held dev fitdev gain allE allN dm dm_sd snr bflux bflux_sd'
        a={k:r[k]for k in keep.split()}
        for k in ('close','wide'):
            for x in ('E','N','R','PA'):
                for s in ('','_sd'):
                    a[k+x+s]=r[k+'_sky_'+x+s]
                if x in ('R','PA'):a[k+'_header_'+x]=r[k+'_header_'+x]
        out.append(a)
    summary('usco_detector',out)
    summary('usco_epochs',read(A+'us_epoch.csv'))
    o=[]
    for (tag,code,prior),g in group(stack(U+'image_*.csv'),'tag code prior').items():
        if tag=='test':continue
        counts(g,12 if tag=='deep'else 4)
        q=dict(tag=tag,code=code,prior=prior,draws=int(sum(floats(g,'n'))),logz=intavg(g,'logz'),
            repeats=len(g),sd=stdev(floats(g,'logz')),minESS=min(floats(g,'ess')),maxw=max(floats(g,'maxw')),
            qr=max(floats(g,'val')))
        assert q['qr']<1.e-6
        q.update(intervals(g,'period ecc sma mass peri posE posN pmE pmN testE testN dist'))
        o.append(q)
    assert len(o)==22
    summary('usco_relative',o)
def gaia():
    out=[];val=[];folds=[]
    d=stack(U+'gaia/fit_*.csv')
    for key,g in group(d,'tag source image option').items():
        tag,src,im,op=key
        if tag=='pilot':continue
        z={};ix={}
        for (k,),u in group(g,'code').items():
            counts(u,12 if tag=='full'else 4)
            j=intavg(u,'logz');z[k]=j;ix[k]=u
            a=dict(tag=tag,image=im,op=op,model=k,n=len(u),ng=int(u[0]['na'])+int(u[0]['nb']),nw=int(u[0]['nw']),
                   draws=sum(floats(u,'n')),ln=j,ln_sd=stdev(floats(u,'logz')),se=se(floats(u,'logz')),
                   qr=max(floats(u,'check')),ess=min(floats(u,'ess')),peak=max(floats(u,'maxWeight')),jitter=mean(floats(u,'jitter')))
            assert a['qr']<1.e-6
            if k in ('gauss','mix','uniform','simple','freeze','photo'):a.update(intervals(u,'beta f massAb width pmag sep period'))
            out.append(a)
        b=dict(tag=tag,image=im,op=op,ln=z['gauss'])
        for r in ('dark','angles','still','freeze','photo','simple','uniform','mix','high'):
            if r in z:b['lnOver_'+r]=b['ln']-z[r]
        val.append(b)
        if tag=='full':
            for k,grp in ix.items():
                v=[]
                for i in range(5):
                    # Average full and training-fold normalizations separately.
                    t=lse([float(r['logz'])-float(r['fold'+str(i)])for r in grp])-log(len(grp))
                    v.append(z[k]-t)
                folds.append(dict(model=k,logScore=sum(v),**{'fold'+str(i):x for i,x in enumerate(v)}))
    assert len(val)==22
    summary('usco_response',out);summary('usco_tests',val)
    d=stack(U+'posterior/predict*.csv')
    t=[];summary_by={a['model']:a for a in folds}
    for (code,),g in group(d,'code').items():
        vals=[]
        for (sid,),h in group(g,'id').items():
            counts(h,12)
            a=dict(model=code,transit=sid,fold=h[0]['fold'],**ave(h,'t u v y res width'))
            a['prediction']=a['y']-a['res']
            vals.append(a['res']);t.append(a)
        assert len(vals)==58
        summary_by[code].update(n=len(vals),rms=sqrt(mean(x*x for x in vals)),mae=mean(abs(x)for x in vals),medianAbs=median(abs(x)for x in vals))
    summary('usco_predictions',t)
    summary('usco_cv',folds)
    o=[]
    for (code,),g in group(stack(U+'posterior/params*.csv'),'code').items():
        counts(g,12)
        q=dict(code=code,n=sum(floats(g,'n')),bound=mean(floats(g,'fBound')))
        q.update(intervals(g,'pi f beta width jitter pmE pmN vE vN speed escape ratio mAb period sma ecc reflex refSpeed'))
        o.append(q)
    summary('usco_kinematics',o)
def short():
    cols='tag mode option code bmass plo phi'
    o=[];t=[];a=[]
    for key,g in group(stack(U+'short/short*.csv'),cols).items():
        if key[0]=='pilot':continue
        h={k:v for (k,),v in group(g,'branch').items()}
        assert set(h)=={'null','A','B','AB','copyA','copyB'}
        b=labels(cols,key)
        z={};e={}
        for k,v in h.items():
            counts(v,{'base':12,'small':8,'vary':4,'more':4}[key[0]])
            z[k]=intavg(v,'ln');e[k]={r['rep']:float(r['ln'])for r in v}
            m=dict(**b,branch=k,ln=z[k],n=len(v),N=sum(floats(v,'n')),minESS=min(floats(v,'ess')),
                  maxw=max(floats(v,'maxw')),check=max(floats(v,'verify')),meanSupport=mean(floats(v,'support')),
                  ln0=intavg(v,'base'),ln_no_image=intavg(v,'withoutCloseUpdate'),ln_8=intavg(v,'ln8'),ln_all=intavg(v,'all'))
            assert m['check']<1.e-6
            m.update(intervals(v,'mA mB aA aB pA pB'));t.append(m)
        b.update(gaps({i:z[k]for i,k in enumerate(['null','A','B','AB'])}))
        b.update(copyBA=exp(z['copyB']-z['copyA']),nrep=len(h['null']))
        for j,k,c in [('B','null','B0'),('AB','A','AB_A'),('copyB','copyA','copyBA'),('A','null','A0')]:
            r=[exp(e[j][i]-e[k][i])for i in e[j]]
            b['se_'+c]=se(r);b['lo_'+c]=min(r);b['hi_'+c]=max(r)
        o.append(b)
    assert len(t)==126,len(t)
    summary('usco_branches',t);summary('usco_short',o)
    cols+=' lo hi mlo mhi'
    for key,g in group(stack(U+'short/bands*.csv'),cols).items():
        if key[0]not in ('base','small'):continue
        h={k:v for (k,),v in group(g,'branch').items()}
        z={i:intavg(h[k],'ln') for i,k in enumerate(['null','A','B','AB'])}
        a.append(dict(**labels(cols,key),**gaps(z),minESS=min(floats(g,'ess')),maxw=max(floats(g,'maxw')),n=len(h['null'])))
    summary('usco_cells',a)
    t=[]
    for key,g in group(stack(U+'short/power*.csv'),'massB mass lo hi').items():
        counts(g,12);m=labels('massB mass lo hi',key)
        m.update(ave(g,'pDetect pClass pTest pMirror pClassGaiaWide pBetter90'))
        m.update(n=sum(floats(g,'n')),seDetect=se(floats(g,'pDetect')),seClass=se(floats(g,'pClass')))
        m.update(intervals(g,'ang snrB snrStar prob assign'))
        t.append(m)
    assert len(t)==104
    summary('usco_power',t)
if __name__=='__main__':images();gaia();short()
