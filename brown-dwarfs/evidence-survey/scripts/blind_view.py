"""Faint-source search diagnostics and physical amplitude checks.
Reported probabilities are Monte Carlo tail areas conditional on the
noise model. Ranks after changing period or source cuts are descriptive.
"""
from bright_view import *
def estimates(g,src):
    z={}
    for tag in src.split():
        x=floats(g,tag)
        if not x:continue
        assert len(x)==len(g)
        z[tag]=median(x);z[tag+'_min']=min(x);z[tag+'_max']=max(x)
    return z
def joined():
    fits=stack(prefix+'blindB/fit*csv');raw=stack(prefix+'limitB/*csv')
    pk='seed mode bandlo bandhi'.split()
    idx=lambda r:tuple(r[t]for t in pk)
    look={idx(r):r for r in raw}
    assert len(look)==len(raw)==len(fits)==770
    rows=[];agg=[]
    for r in fits:
        z=look[idx(r)]
        for k in 'key rv frame rep nA nB nHip nrv nfreq df'.split():assert r[k]==z[k]
        assert abs(float(z['gridchi'])-float(r['peak']))<.0005
        assert abs(float(z['gridP'])-float(r['period']))<1.e-6
        assert float(z['dual_gap'])<2.e-8 and float(z['const_check'])<1.e-6
        assert float(z['peak'])+1.e-7>=float(z['gridchi'])
        assert float(z['heavy_peak'])<=float(z['peak'])+1.e-6
        if r['mode']!='freeA':
            assert float(z['heavy_peak'])<float(z['heavy_ecc_bound'])+1.e-6
        assert max(abs(float(r[k]))for k in 'qr derivative compression orth correlation direct'.split())<2.e-5
        row=dict(**z,**{a:r[a]for a in 'fixed tail unit_tail critical critical05 direct nnoise orth correlation span full'.split()})
        rows.append(row)
    summary('blind_replicates',rows)
    for idx0,g in labels(rows,'key rv frame mode bandlo bandhi'):
        assert len(g)==len(set(r['seed']for r in g))==10
        s=dict(**idx0,anchors=len(g),nulls=int(sum(floats(g,'nnoise'))))
        stats(s,g,'nA nB nHip nrv df nfreq span full MB')
        s.update(estimates(g,'jitterB scale tail unit_tail fixed critical period peak amp minor amp05 amp13 equiv drop9_m ratio_peak heavy_peak ratio_near heavy_near ratio_ecc_bound heavy_ecc_bound'))
        s['mass_compatible']=sum(float(r['amp'])<=float(r['amp13'])for r in g)
        s['below01']=sum(x<.01 for x in floats(g,'tail'))
        s['resolution_bins']=(1./s['period_min']-1./s['period_max'])*s['span']
        agg.append(s)
    summary('blind_companion',agg)
    # Distinct source comparisons only, in the specified band and model.
    block=[]
    for idx0,g in labels(agg,'mode bandlo bandhi'):
        assert len(g)==11
        for tag in ('tail','unit_tail'):
            v=min(g,key=lambda r:r[tag])
            block.append(dict(**idx0,stat=tag,n=len(g),minimum_key=v['key'],raw=v[tag],at01=sum(x[tag]<.01 for x in g),
                              eleven_times_min=min(1.,11*v[tag]),ranked_period=v['period']))
    summary('blind_family',block)
def injections():
    src=stack(prefix+'blindB/inject*csv')
    out=[]
    for idx,g in labels(src,'key rv frame mode bandlo bandhi source lo hi mass'):
        assert len(g)==10
        assert len({r['seed']for r in g})==10
        row=dict(**idx,count=int(sum(floats(g,'n'))))
        for tag in 'e both oracle any01 recovered01 frequency any05 recovered05'.split():
            row[tag]=mean(floats(g,tag));row[tag+'_sd']=rms(g,tag)
        stats(row,g,'alpha speed snr50')
        assert row['any01']>=row['recovered01'] and row['recovered05']>=row['recovered01']
        if row['source']=='A'and row['mode']=='solo':assert row['snr50']==0.
        out.append(row)
    summary('blind_injection',out)
    count=sum(x['count']for x in out if x['mode']=='joint'and float(x['bandlo'])==.5 and float(x['bandhi'])==300)
    assert count==788480,count
def odds():
    fits=stack(prefix+'standFull/*csv')+stack(prefix+'standAlt/*csv')
    assert len(fits)==(136+96)*2
    out=[]
    for idx,g in labels(fits,'key mode harm lo hi'):
        assert len(g)==len({x['seed']for x in g})
        v=dict(**idx,ntrials=int(sum(floats(g,'N'))),runs=len(g))
        for a in 'n drop rank days span s jitter noise catalog_n catalog_p catalog_tail nfreq grid_peak grid quadratic period peak axis offset'.split():
            x=floats(g,a)
            if x:assert max(x)==min(x);v[a]=x[0]
        for a in ('fixed','unit','wild','wild_unit'):
            num=int(sum(floats(g,a)));v[a]=(1.+num)/(1.+v['ntrials'])
            v[a+'_count']=num;v[a+'_01']=median(floats(g,a+'_01'))
        out.append(v)
    summary('blind_standalone',out)
    families=[]
    for tag,g in labels([q for q in out if q['mode']in ('core','fifth') and q['harm']in ('0','5')],'mode harm lo hi'):
        assert len(g)==34
        for ch in ('fixed','unit','wild','wild_unit'):
            x=min(g,key=lambda q:q[ch])
            vals=[r[ch]for r in g]
            h=next(z for z in g if z['key']=='w27')
            families.append(dict(**tag,method=ch,N=len(vals),low=x[ch],first=x['key'],n01=sum(a<.01 for a in vals),
                      n05=sum(a<.05 for a in vals),w27=h[ch],w27rank=1+sum(a<h[ch]for a in vals),multiply34=min(1.,34*h[ch])))
    summary('blind_standalone_family',families)
def folds():
    d=stack(prefix+'fallTrial/cuts*csv')+stack(prefix+'fallExtra/cuts*csv')
    assert len(group(d,'key mode harm'))==27
    out=[]
    for idx,g in labels(d,'key mode harm plan'):
        if idx['plan']=='all':continue
        assert len(set(r['index']for r in g))==len(g)
        v=dict(**idx,folds=len(g),n=g[0]['n'],total=int(sum(floats(g,'held'))),target=g[0]['target'],hits=int(sum(floats(g,'hit'))),
               blind=sum(floats(g,'score')),fixed=sum(floats(g,'selected')),wins=sum(x>0. for x in floats(g,'score')))
        v.update(estimates(g,'peak period fixedP fixed_amp score selected axis cap13'))
        if idx['key']=='w27':assert int(v['n'])==v['total']
        out.append(v)
    summary('blind_omissions',out)
    summary('hd164507_influence',[x for x in stack(prefix+'fallTrial/data*.csv')if x['mode']=='core' and x['harm']=='0'])
if __name__=='__main__':
    joined();injections();folds()
    if '--focus'not in sys.argv:odds()
