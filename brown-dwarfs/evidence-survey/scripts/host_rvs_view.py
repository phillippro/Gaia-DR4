"""Tie J1351 velocity searches and spectral predictions to unique scans."""
from pair_views import *
from math import hypot,atan2,pi,sin,cos,expm1
R='cold/rvs_control/'
ID='tag ref part weight vis model'
def ident(r,k):return tuple(r[i]for i in k.split())
def count(vis,mode):
    return (70 if vis=='all'else 57)-2*int(mode in ('field','angle'))
def main():
    scans=read(R+'w23_epochs.csv')
    keep={s['tid']for s in scans if s['keep']=='1'}
    tids={s['tid']for s in scans}
    assert len(scans)==len(tids)==70 and len(keep)==57
    assert sum(bool(s['theta'])for s in scans)==68
    assert max(map(abs,floats(scans,'offset_s')))<45.
    assert all(int(s['deblend'])==0 for s in scans if s['tid']in keep)
    templ=stack(R+'w23/summary_*.csv')
    ids='ref mask weight filt';single=group(stack(R+'w23/single_*.csv'),ids)
    assert len(templ)==len(single)==24
    for d in templ:
        v=single.pop(ident(d,ids))
        assert len(v)==int(d['n']) and {r['tid']for r in v}==(tids if d['filt']=='all'else keep)
    summary('host_spectra',templ)
    summary('host_velocity_epochs',scans)
    control=[];all_peaks=[];tab=[]
    for tag,n in [('hrDop',18),('hrLines',20)]:
        obs=stack(R+tag+'/best_*.csv')
        tests=stack(R+tag+'/search_*.csv')
        assert len(obs)==12*n and len(tests)==4*n
        bound(tests,'error',1.e-9);bound(tests,'check',1.e-9)
        g=group(tests,ID)
        assert len(g)==n
        for lab,peaks in labels(obs,ID):
            w=g.pop(ident(lab,ID))
            a={r['rank']:r for r in peaks}
            assert sorted(a)==sorted(['at1','at2']+['peak'+str(i)for i in range(1,11)])
            top=a['peak1'];s={**top}
            assert int(top['n'])==count(top['vis'],top['model'])
            for r in peaks:
                r['phase_max']=atan2(float(r['sin']),float(r['cos']))/(2.*pi)
                assert abs(float(r['K'])-hypot(float(r['sin']),float(r['cos'])))<1.e-8
                assert float(r['min_mass'])<=13.+1.e-6
                if r.get('raw_width'):
                    assert float(r['gradient'])<1.e-5
                    r['delta_exact']=float(r['raw_width'])-float(r['power'])
                all_peaks.append(r)
            x={d['trial']:d for d in w}
            assert len(x)==4
            s['phase_max']=top['phase_max']
            s['at_1p26085']=a['at1']['power'];s['at_2p022']=a['at2']['power']
            for kind in ('normal','single','d3','d14'):
                u=x[kind];rep=int(u['reps'])
                assert rep in (511,1023)
                assert abs((1+int(u['bigger']))/(rep+1)-float(u['tail']))<1.e-12
                assert all(u[j]==top[j]for j in ['P','power'])
                assert float(u['q99'])>=float(u['q95'])>=float(u['med'])
                s['tail_'+kind]=u['tail']
                s['draws']=rep
            tab.append(s)
        assert not g;control+=tests
    summary('host_velocity_search',tab)
    summary('host_velocity_peaks',all_peaks)
    summary('host_velocity_null',control)
    cross=stack(R+'hrCross/cross_*.csv')
    assert len(cross)==len(group(cross,'ref vis mode period'))==120
    bound(cross,'derivative',1.e-5);bound(cross,'check',1.e-8)
    for d in cross:
        assert int(d['n'])==count(d['vis'],d['mode'])
        v=lambda k:float(d[k])
        inc=v('metal')+v('calcium')-v('joint')
        assert abs(inc-v('delta'))<1.e-6 and inc>=-1.e-6
        assert min(v('calcium')-v('ca_given_metal'),v('metal')-v('metal_given_ca'))>-1.e-6
        for k in ('metal','ca'):
            a=v(k+'_cos');b=v(k+'_sin');h=v(k+'_K')
            assert abs(h-hypot(a,b))<1.e-9
            xx=v(k+'_xx');xy=v(k+'_xy');yy=v(k+'_yy')
            assert xx*yy>xy**2 and xx>0.
            d[k+'_seK']=sqrt(xx*a*a+2.*xy*a*b+yy*b*b)/h
        d['phase_diff']=(v('ca_phi')-v('metal_phi')+.5)%1.-.5
        d['shared_extra']=v('joint')-max(v('metal'),v('calcium'))
    summary('host_velocity_bands',cross)
if __name__=='__main__':main()
