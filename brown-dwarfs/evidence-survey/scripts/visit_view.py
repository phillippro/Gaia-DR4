"""Summarize GRAVITY single-epoch and combined analyses.

Do not count pipeline, bootstrap and published versions as separate points.
A calibrated noise threshold from sign flips is conditional on the choice of
blocks. The contrast response is a recovery experiment in coherent flux.
"""
from robust_summary import *
import itertools
L='gravity/astrometry/'
def visits():
    out=[];peaks=[];allmodes=[];mp=[]
    for s in stack(L+'quality_*.csv'):
        night=s['night']
        r=s.copy()
        for u in read(L+'empirical_'+night+'.csv'):
            if u['mode'] in ('bracket','cluster','split'):
                for k in ('eE','eN','rho','east','north'):r[u['mode']+'_'+k]=u[k]
        rng=stack(L+'randomization_'+night+'.csv')
        for u in rng:
            if u['interior']=='0':
                r['p_'+u['unit']]=u['randomization_p']
        order=stack(L+'mode_stats_'+night+'_*.csv')
        main=[a for a in order if a['variant']=='standard' and a['prior']=='main']
        if main:
            assert len(main)==1
            v=main[0];r.update({k:v[k] for k in ('variance','scale','nmode','bestw','best_boot','mass2','mass5','loss','uniform_sky')})
            ms=stack(L+'mixture_'+night+'_*.csv')
            for key,g in sorted(group(ms,'variant prior').items()):
                g.sort(key=lambda v:int(v['rank']))
                assert abs(sum(floats(g,'weight'))-1.)<2.e-5
                for x in g[:5]:allmodes.append(x)
                p=next(x for x in order if (x['variant'],x['prior'])==key)
                def dist(q):return math.hypot(float(q['east'])-float(r['east']),float(q['north'])-float(r['north']))
                mp.append(dict(p,offset=dist(g[0]),mass_close=sum(float(x['weight']) for x in g if dist(x)<1.),
                               east=g[0]['east'],north=g[0]['north'],other=dist(g[1]) if len(g)>1 else ''))
                if key==('standard','main'):
                    for x in g[:5]:peaks.append(x)
                    for i,x in enumerate(g[:2]):
                        for k in ('weight','east','north','bootstrap','local_eE','local_eN','local_rho','bracket','valid'):
                            r['peak'+str(i+1)+'_'+k]=x.get(k,'')
                    if len(g)>1:r['sep2']=dist(g[1])
        out.append(r)
    summary('raw_visits',out);summary('raw_fringe_peaks',peaks);summary('raw_mode_checks',mp)
def light():
    signs=stack(L+'contrast_*_??.csv');detail=[];out=[]
    for (hd,n,lev),g in sorted(group(signs,'hd night level').items()):
        base=next((t for t in g if t['job']=='0'),None)
        if not base:continue
        assert len(g)==len(set(t['job'] for t in g))
        a=dict(base,count_settings=len(g));join(a,g,'dE dN contrast global_tail peak noise')
        a['maxerr']=max(floats(g,'max_template_err'))
        out.append(a)
    summary('light_search',out)
    trials=stack(L+'inject_*_??.csv')
    for (hd,n,r,q),g in sorted(group(trials,'hd night radius ratio').items(),key=lambda h:(h[0][0],h[0][1],float(h[0][2]),float(h[0][3]))):
        base=next((t for t in g if t['job']=='0'),None)
        if not base:continue
        assert all(0<=float(t['localize'])<=float(t['detect'])<=1 for t in g)
        a=dict(hd=hd,night=n,radius=r,ratio=q,detect=base['detect'],locate=base['localize'],trials_each=base['trials'],
            angles=base['angles'],count_settings=len(g))
        join(a,g,'detect localize')
        detail.append(a)
    summary('light_response',detail)
    out=[]
    for (hd,n,R),g in group(detail,'hd night radius').items():
        row=dict(hd=hd,night=n,radius=R)
        for k in ('detect','locate','localize_lo','localize_mid','localize_hi'):
            for lev in (.5,.9):
                # Minimum tested fraction that cleared the criterion at this
                # and every higher sampled contrast. No radial interpolation.
                s=sorted(g,key=lambda x:float(x['ratio']))
                a=[r for i,r in enumerate(s) if min(floats(s[i:],k))>=lev]
                row[k+str(round(100*lev))]=a[0]['ratio'] if a else ''
        out.append(row)
    summary('light_grid',out)
def fits():
    for tag,keys,cols,res in [
        ('model','hd key case rule j','logz G16 G50 G84 annual16 annual50 annual84 MB50 axis50 ecc50 B0_p50 B0_m50 B0_m95 B0_alpha50 A0_m50 ess','raw_models'),
        ('edge','hd key case rule j larger','nested bridge overlap split_error','raw_odds'),
        ('probs','hd key case rule j night rank','sky_weight adopted east north draws_se kept loss','raw_probabilities'),
        ('point','hd key case rule j mjd included','E16 E50 E84 N16 N50 N84 dE16 dE50 dE84 dN16 dN50 dN84 dR50 Bvel50 Avel50','raw_ephemeris')]:
        out=[]
        for key,g in sorted(group(stack('tables/fringe_'+tag+'_*_[0-9].csv'),keys).items()):
            assert len(g)==len(set(x['rep'] for x in g))
            r=dict(zip(keys.split(),key),repeats=len(g))
            join(r,g,cols)
            if tag=='edge':
                r.update(BF=exp(r['bridge_mid']),BF_lo=exp(r['bridge_lo']),BF_hi=exp(r['bridge_hi']),
                    resolved=int(len(g)==3 and r['bridge_hi']-r['bridge_lo']<.5 and r['overlap_lo']>.05))
            out.append(r)
        summary(res,out)
if __name__=='__main__':
    import math
    visits();light();fits()
