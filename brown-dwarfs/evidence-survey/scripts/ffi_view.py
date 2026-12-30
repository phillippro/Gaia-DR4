"""Audit TESS detector transfer, blind searches and aperture controls."""
from pair_views import *
import numpy as np
from collections import Counter
from math import hypot
U='cold/ffi/'
def F(tag,stem):return stack(U+tag+'/'+stem+'_*.csv')
def eq(r,key):return tuple(r[k]for k in key.split())
def summarize():
    down=stack(U+'w*_downloads.csv')
    t={eq(a,'key sector'):a for a in stack(U+'w*_timing.csv')}
    assert len(down)==len(t)==16 and sum(int(d['used'])for d in down)==65856
    fits=F('light','fit')
    assert len(fits)==96 and len(group(fits,'key sector case'))==96
    bound(fits,'check',1.e-7)
    tr=F('light','transfer');g=group(tr,'key sector case')
    assert len(tr)==96*21 and len(g)==96
    bn={eq(a,'key sector case'):a for a in stack(U+'w*_bins.csv')}
    assert len(bn)==96
    summary('tess_transfer',tr)
    for r in fits:
        assert int(r['status'])>0 and float(r['singular'])>1.e-3
        k=eq(r,'key sector case')
        d=bn.pop(k)
        assert d['total']==r['n'] and d['valid']==r['kept']
        r.update(groups=d['groups'],integration_s=d['effective_s'])
        v=g.pop(k)
        for src in ('A','B','C'):
            z=[a for a in v if a['input']==src];assert len(z)==7
            truth=next(a for a in z if a['response']=='fitted')
            if r['case']in ('full','split','basic','broad'):
                assert all(abs(float(truth[b])-int(b==src))<1.e-6 for b in 'ABC')
            p=floats(z,'B')
            r[src+'_to_B_min']=min(p);r[src+'_to_B_max']=max(p)
        r['formal_rel']=float(r['B_sigma'])/float(r['B_f'])
    assert not bn and not g
    table=[]
    for a in down:
        k=eq(a,'key sector')
        q=next(u for u in fits if eq(u,'key sector')==k and u['case']=='full')
        b=t[k]
        assert a['used']==q['n']==b['n']
        table.append(dict(**a,**{p:b[p] for p in ('min_s','median_s','max_s','max_diff_AB_s','cadence_offset_s')},
                          **{p:q[p]for p in 'kept groups integration_s A_f B_f C_f AB BC B_sigma B_scatter fit A_to_B_min A_to_B_max B_to_B_min B_to_B_max'.split()}))
    assert sum(int(r['groups'])for r in table)==30220
    bound(table,'max_diff_AB_s',.15)
    summary('tess_fields',table)
    summary('tess_scenes',fits)
    arch=read(U+'archive_data.csv')
    assert Counter(r['source']for r in arch)=={'SPOC':8,'QLP':14,'DV':1}
    assert len(set(v['sha256']for v in arch))==23
    assert sum(int(r['kept'])for r in arch if r['source']=='SPOC')==103968
    assert sum(int(r['kept'])for r in arch if r['source']=='QLP')==57685
    summary('tess_archive',arch)
    summary('tess_ephemerides',read(U+'ephemerides.csv'))
def tce():
    t=read(U+'dv_ephemeris.csv')
    assert len(t)==1 and int(t[0]['NTRANS'])==2
    v=read(U+'dv_flare.csv');c=read(U+'dv_coverage.csv')
    assert len(v)==15 and len(c)==56
    bound(v,'test',.002)
    f=read(U+'dv_depths.csv')
    assert len(f)==246 and {r['sector']for r in f}=={'15','22','48'}
    bound(f,'model_check',1.e-5)
    for r in f:
        r['units']='electron/s'if r['source']in ('TP','FFI')else 'ppt'
        r['conservative']=max(float(r[k])for k in ('white','err15','err45'))
    q=read(U+'pixels_w33_15-22.csv');th=read(U+'dv_throughput.csv')
    assert len(q)==len(th)==2
    bound(q,'wcs_diff',.06);bound(q,'check_e_s',.001)
    for r in th:
        a=next(d for d in q if d['sector']==r['sector'])
        assert abs(float(a['ap_B'])-float(r['apB']))<1.e-8
        assert abs(float(r['required_B'])*float(r['apB'])-float(r['pdc'])*float(r['fraction'])*float(t[0]['TDEPTH'])*1.e-6)<1.e-5
    for k,a in [('ephemeris',t),('depths',f),('throughput',th),('coverage',c),('flare',v),('aperture',q)]:
        summary('tce_'+k,a)
def boxes():
    ob=F('ffiB0','peaks');z=F('ffiB0','sections')
    init=F('ffiB0','clean')
    assert (len(init),len(ob),len(z))==(64,480,708)
    bound(ob,'error',1.e-6)
    vi=group(z,'key site sign rank')
    for r in ob:
        assert abs(float(r['normal'])*float(r['sd'])-float(r['score']))<1.e-6
        if int(r['rank'])<=6:
            a=vi.pop(eq(r,'key site sign rank'))
            assert len(a)==int(r['nsec'])and sum(int(i['inside'])for i in a)==int(r['npts'])
            assert abs(sum(floats(a,'part'))-1.)<1.e-6
    assert not vi
    control=F('ffiBnull','null')
    assert len(control)==1536 and len(group(control,'seed draw'))==1536
    bound(control,'error',1.e-6)
    nulls=[];peaks=[]
    for v in ob:
        if v['site']=='B'and v['rank']=='1'and v['sign']=='1':
            r=v.copy()
            for s,field in [('0.45','short'),('2','long')]:
                g=[a for a in control if a['scheme']==s and a['key']==v['key']]
                assert len(g)==256 and len(set(a['seed']for a in g))==16
                assert all(a['bank']==v['bank']and a['nh']==v['nh']for a in g)
                x=np.array(floats(g,'normal'));obs=float(v['normal'])
                y=int(np.sum(x>=obs))
                # Finite-sample cut. A score strictly above x_(255)
                # has at most one larger null score out of 256.
                k=int(np.ceil(.99*(1+len(x))))-1
                cut=np.sort(x)[k]
                row=dict(key=v['key'],site='B',scheme=s,rank=k+1,n=len(x),above=y,p=(y+1.)/(1.+len(x)),score=obs,
                    median=np.median(x),q95=np.quantile(x,.95),q99=np.quantile(x,.99),cut=cut,peak=max(x))
                nulls.append(row)
                r['p_'+field]=row['p'];r['q_'+field]=cut
            r['threshold']=max(r['q_long'],r['q_short'])
            peaks.append(r)
    assert len(peaks)==3 and len(nulls)==6
    for n,v in [('transits',peaks),('box_peaks',ob),('box_folds',z),('transit_nulls',nulls),('cadences',init)]:
        summary('tess_'+n,v)
def harmonics():
    peaks=[];detail=[];cal=[]
    keys='key case site method selection fast'
    for tag,n,nsec,nnull in [('ffiH0',384,1600,6120),('apMain',440,1628,5100),('apOne',1936,1628,0)]:
        p=F(tag,'power');sec=F(tag,'coherence');w=F(tag,'null')if nnull else []
        assert (len(p),len(sec),len(w))==(n,nsec,nnull)
        bound(p,'check',1.e-6);bound(p,'matrix',2.e-6)
        g=group(sec,keys+' label harmonics')
        for r in p:
            u=g.pop(eq(r,keys+' label harmonics'),[])
            if u:
                assert abs(sum(floats(u,'gain'))-float(r['power']))<1.e-4
                assert sum(int(a['n'])for a in u)==int(r['n'])
                if len(u)>1:assert abs(sum(floats(u,'test'))-float(r['holdout']))<1.e-4
                assert abs(sum(floats(u,'own'))-float(r['free']))<1.e-4
            elif r['label'].startswith('peak'):assert int(r['label'][4:])>5
            else:raise KeyError(r)
            assert abs(float(r['amplitude'])-hypot(float(r['cos']),float(r['sin'])))<1.e-6
            unit='electron/s'if tag=='ffiH0'else 'ppt'
            peaks.append(dict(source=tag,unit=unit,**r))
            detail.extend(dict(source=tag,unit=unit,**v)for v in u)
        assert not g
        for lab,a in labels(w,keys+' scheme')if w else []:
            assert len(a)==len(set(i['draw']for i in a))==255
            for mode in ['global']+[k[:-4]for k in a[0]if k.endswith('_obs')]:
                x='power'if mode=='global'else mode
                y='obs'if mode=='global'else mode+'_obs'
                p0=float(a[0][y])
                vals=floats(a,x)
                above=sum(t>=p0 for t in vals)
                cal.append(dict(**lab,trial=mode,seed=a[0]['seed'],score=p0,above=above,n=len(a),p=(1.+above)/(1+len(a)),
                                q95=np.quantile(vals,.95),q99=np.quantile(vals,.99)))
    summary('tess_harmonics',peaks)
    summary('tess_coherence',detail)
    summary('tess_harmonic_controls',cal)
    summary('tess_periods',[a for a in peaks if a['label']=='peak1'and a['harmonics']=='1'])
def main():
    summarize();tce();boxes();harmonics()
if __name__=='__main__':main()
