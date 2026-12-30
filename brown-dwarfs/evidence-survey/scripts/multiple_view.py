"""Absolute A+B astrometry and independent spectra for the hierarchical systems."""
from robust_summary import *
from scipy.special import logsumexp
import numpy as np
def avg(y):return float(logsumexp(y)-np.log(len(y)))
def readfits():
    fits=stack('multiples/orbit_*.csv')
    assert len(set((i['pair'],i['tag'],i['model'],i['rep']) for i in fits))==len(fits)
    return fits
def orbit(fits):
    out=[];par=[]
    br=stack('multiples/bridge_*.csv')
    for (pair,tag),g in sorted(group(fits,'pair tag').items()):
        col=group(g,'model')
        for (j,),u in col.items():
            z=dict(pair=pair,tag=tag,model=j,label=u[0]['hypothesis'],n=len(u),
                   logz=avg(floats(u,'logz')),miness=min(floats(u,'ess')),max_error=max(floats(u,'error')))
            join(z,u,'logz pBound pNode')
            for k in ('P0 T0 e0 cosi0 inc0 alpha0 pi K0 K0phot Kscale J0 J1 Jvis Jir rhoJ rhoCCD MB mAb PA PB mA mB qB KA KB alphaB').split():
                if k+'_50' not in u[0]:continue
                for q in ('05','16','50','84','95'):z[k+'_'+q]=median(floats(u,k+'_'+q))
            par.append(z)
        for a,b in (('0','2'),('0','1'),('0','4'),('0','5'),('1','3'),('2','3'),('1','2')):
            if (b,) not in col or (a,) not in col:continue
            small={r['rep']:float(r['logz']) for r in col[a,]};big={r['rep']:float(r['logz']) for r in col[b,]}
            keys=sorted(set(small)&set(big))
            if len(keys)<2:continue
            L=avg([big[j] for j in keys])-avg([small[j] for j in keys])
            q=[r for r in br if r['pair']==pair and r['tag']==tag and r['small']==a and r['big']==b]
            z=dict(pair=pair,tag=tag,alternative=b,base=a,n=len(keys),nested=L,nbridge=len(q))
            join(z,[dict(delta=big[k]-small[k]) for k in keys],'delta')
            if q:
                join(z,q,'ln overlap half')
                if len(q)==len(keys):
                    z.update(lnRatio=z['ln_mid'],ratio=exp(z['ln_mid']),bridge_minus_nested=z['ln_mid']-L)
            out.append(z)
    summary('hierarchy_odds',out);summary('hierarchy_fits',par)
    summary('hierarchy_joint',stack('multiples/params_*.csv'))
    summary('hierarchy_A',stack('multiples/primary_*.csv'))
    summary('hierarchy_null',stack('multiples/null_*.csv'));summary('hierarchy_power',stack('multiples/injected_*.csv'))
def stellar():
    g=stack('multiples/test_rv_*.csv')
    tab=[]
    for (v,k),a in sorted(group(g,'version group').items()):
        active=max(int(r['trial']) for r in a);u=[r for r in a if int(r['trial'])==active]
        c=group(u,'model amplitude')
        def col(s):return avg(floats(c[tuple(s.split())],'score'))
        A,B,C,H,T=map(col,['gaia predicted','constant constant','short quoted','gaia amplitude','short amplitude'])
        r=dict(version=v,channel=k,n=len(u)//5,draws=u[0]['n'],G_minus_flat=A-B,G_minus_short=A-C,
               matched_K=H-T,logz_P=A,logz_0=B,logz_14=C,bothsign=np.mean(floats(c['gaia','predicted'],'positive')),
               maximum_step=max(floats(u,'quad')))
        tab.append(r)
    summary('hierarchy_rv',tab)
def spectra(fits):
    a=stack('multiples/pix_*_main_*.csv')+stack('multiples/pix_*_second_*.csv')
    summary('pixel_tracks',read('multiples/pixel_tracks.csv'))
    base={(r['tag'],r['model'],r['rep']):float(r['logz']) for r in fits if r['pair']=='j1633'}
    rows=[];changes=[]
    for (tag,t,s,l,k),u in sorted(group(a,'tag template subset layer offset').items()):
        param=dict(tag=tag,template=t,selection=s,layer=l,offset=k)
        full={};ex={}
        for (j,),h in sorted(group(u,'model').items()):
            assert len({r['rep'] for r in h})==len(h)
            before=np.array([base[tag,j,r['rep']] for r in h])
            gain=lambda name:float(logsumexp(before+np.array(floats(h,name)))-logsumexp(before))
            z=avg(before);full[j]=gain('joint');ex[j]=z
            v=dict(**param,j=j,n=len(h),npt=h[0]['n'],A=gain('A'),B=gain('B'),increment=full[j],
                   min_ess=min(floats(h,'nESS')),max_split=max(floats(h,'split')),joint_z=z+full[j])
            join(v,h,'joint piPlus post_s p32ini p32post mBini mBpost')
            rows.append(v)
        for i,j in [('0','1'),('0','2'),('1','2'),('1','3'),('0','4'),('0','5')]:
            if i not in full or j not in full:continue
            changes.append(dict(**param,alt=j,base=i,sky=ex[j]-ex[i],spectra=full[j]-full[i],sum=ex[j]-ex[i]+full[j]-full[i]))
    summary('pixel_update',rows);summary('pixel_ratios',changes)
if __name__=='__main__':
    a=readfits();orbit(a);stellar();spectra(a)
