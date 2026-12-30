"""Combine TESS-conditioned trials without counting the optical measurements twice."""
from pair_views import *
from math import expm1,log1p,isfinite
def keys(d,cols):return tuple(d[x]for x in cols.split())
def close(a,b,t=1.e-7):assert abs(a-b)<t*(1.+abs(b)),(a,b)
def num(r,name):return float(r[name])
def reconstruct(weights,data,outer,scrambles):
    # Each optical likelihood appears once, under the very same
    # TESS ephemeris used in the Gaia phase. A timing-independent
    # baseline is available in closed form. Subtract its Monte Carlo
    # realization and add the known mean to reduce ratio noise.
    results=[];health=[]
    fields='tag clock site shape noise primary component e rho mass'
    at=group(data,fields+' rep weight')
    for lab,series in labels(data,fields+' weight'):
        mode=lab['weight'];matched=mode=='match'
        assert len({r['rep']for r in series})==len({r['seed']for r in series})==len(series)==scrambles
        ok=[r for r in series if int(r['use'])]
        valid=sum(floats(series,'use'));denom=sum(int(t['ns'])*int(t['nnode'])//2 for t in series)
        w=1. if mode in ('time','match')else num(weights[keys(lab,'clock site shape noise')],'ln_'+mode+'_factor')
        for r in series:
            assert r['tag']==outer
            assert int(r['use'])<=int(r['ns'])*int(r['nnode'])//2
            close(num(r,'allowed'),int(r['use'])*2./(int(r['ns'])*int(r['nnode'])))
            close(num(r,'optical'),w)
        row=dict(**lab,share=valid/denom,states=sum(int(t['ns'])for t in series),
            draws=valid,nnode=series[0]['nnode'],nstar=series[0]['nstar'],reps=len(ok),optical=w)
        if not ok:
            assert matched
            results.append(dict(**row,flag=1,why='no common support'))
            continue
        peak=[];ess=[]
        for k in (['s','a','b']if matched else ['s','a','b','ab']):
            logs=[num(r,k)+log(num(r,'prior'))for r in ok]
            g=[exp(j-lse(logs))for j in logs]
            ess.append(1./sum(x*x/num(r,k+'_ess')for x,r in zip(g,ok)))
            peak.append(max(x*num(r,k+'_peak')for x,r in zip(g,ok)))
        row.update(min_eff=min(ess),peak=max(peak))
        pairs=[('b','s','B0'),('a','s','A0')]+([('b','a','BA')]if matched else [('ab','a','bothA')])
        row.update(flag=int(len(ok)!=8 or min(ess)<800 or max(peak)>.025),why='')
        for k,b,q in pairs:
            contrast(row,ok,k,b,q,'prior')
            er=qpool(ok,k+'_even','prior')-qpool(ok,b+'_even','prior')
            row['half_'+q]=abs(er-row['ln_'+q])
            if matched or q=='A0':continue
            def corrected(g,suffix=''):
                tx=[];ty=[]
                for r in g:
                    t,=at[keys(r,fields+' rep')+('time',)]
                    # All physically allowed timing draws share the
                    # same baseline support (checked in timing_joint).
                    assert r['use']==t['use']
                    b0=num(t,b+suffix)+log(num(t,'prior'))
                    den=num(r,b+suffix)+log(num(r,'prior'))
                    gain=expm1(num(r,k+suffix)-num(r,b+suffix))
                    tx.append(b0);ty.append((den,gain))
                l=lse(tx)
                return log1p(sum(exp(den-l)*gain for den,gain in ty)/w)
            ref=corrected(ok);allc=[corrected([r])for r in ok]
            if mode=='time':close(ref,row['ln_'+q])
            row['sky_'+q]=exp(ref)
            row['joint_'+q]=exp(ref)*w
            row['se_sky_'+q]=stdev(allc)/sqrt(len(ok))if len(ok)>1 else 0.
            row['raw_change_'+q]=abs(ref-row['ln_'+q])
            row['node_change_'+q]=abs(ref-corrected(ok,'_even'))
        if matched:
            close(row['BF_BA'],row['BF_B0']/row['BF_A0'])
        else:
            qmid(row,ok,'K amp axis width depth period')
            for j in ('K','amp','axis','width','depth','period'):
                assert 0.<row[j+'05']<=row[j+'50']<=row[j+'95']
            if mode=='time':
                for t in ok:
                    close(num(t,'s'),num(t,'s_even'))
                    close(num(t,'a'),num(t,'a_even'))
        results.append(row)
    return results
def run(tags,trial=False):
    opt={}
    for r in read('results/forced_posterior.csv'):
        if r['band']!='joint'or r['subject']!='B'or r['variant']!='main'or r['test']!='default':continue
        q=(r['clock'],r['channel'],r['shape'],r['noise'])
        assert q not in opt;opt[q]=r
    models=[];stats=[]
    for tag in tags:
        d=rows(tag,'j')
        assert d
        for k,e in [('pointing',1.e-6),('state',1.e-5),('check',.001),('checksky',1.e-5),('match_error',2.e-7)]:bound(d,k,e)
        jobs=group(d,'primary component rep')
        assert len(jobs)==(1 if trial else 32)
        for lab,h in labels(d,'primary component rep'):
            assert len(h)==len(group(h,'clock site shape noise e rho mass weight'))
            meta={k:max(abs(x)for x in floats(h,k))for k in ('pointing','state','check','checksky','match_error')}
            stats.append(dict(tag=tag,**lab,n=len(h),**meta))
        v=reconstruct(opt,d,tag,1 if trial else 8)
        models+=v
        print(tag,len(jobs),len(d),len(v),sum(r['flag']for r in v),flush=True)
    if trial:return
    ranges=[]
    values='BF_A0 BF_B0 BF_BA BF_bothA sky_B0 sky_bothA joint_B0 joint_bothA se_sky_bothA node_change_bothA raw_change_bothA K50 amp50 depth50 width50 min_eff peak share'
    for label,g in labels(models,'tag clock site shape noise e rho mass weight'):
        assert len(g)==4
        f=[r for r in g if not r['flag']]
        row=dict(**label,n=len(f),optical=g[0]['optical'])
        for k in values.split():
            v=[float(r[k])for r in f if k in r]
            if v:row.update({k+'_min':min(v),k+'_max':max(v)})
        ranges.append(row)
    summary('timing_checks',stats)
    summary('timing_sky',models);summary('timing_ranges',ranges)
if __name__=='__main__':
    import sys
    tags=sys.argv[1:]or ['timeSky']
    run(tags,tags==['timeTry'])

