"""Compare the RP decline against the published H-alpha time series using two matching rules."""
import csv
from pathlib import Path
from statistics import median
from bisect import bisect_right

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
def read(name):
    with (OUT/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def save(fname,rows):
    with (OUT/(fname+'.csv')).open('w') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def main():
    pairs=read('ground_pairs')
    ids=sorted(set(x['jd'] for x in pairs))
    assert len(ids)==12 and len(pairs)==29
    out=[]
    for jd in ids:
        p=[x for x in pairs if x['jd']==jd]
        assert len({x['L_ref'] for x in p})==1
        ref=float(p[0]['L_ref'])
        m=lambda key:median(float(x[key]) for x in p)
        out.append(dict(jd=jd,N=len(p),RP_day=m('t'),delta_day=m('dt'),RP_L41=m('L41'),ground_L41=ref,ratio=m('L41')/ref))
    save('ground_epoch_check',out)
    ratios=[z['ratio'] for z in out]
    print('Nearest unique spectra, 15 d, min/median/max',min(ratios),median(ratios),max(ratios))
    assert .77<median(ratios)<.79 and 4.18<max(ratios)<4.20
    tab=read('Tartaglia_rest')
    t=[float(v['t']) for v in tab]
    assert t==sorted(t)
    L=[float(v['L41']) for v in tab]
    fits={v['interval']:v for v in read('partition') if v['lab']=='reference'}
    rate=float(fits['fixed']['rate'])
    assert rate==float(fits['rise']['rate'])
    bright=next(r for r in read('window_fluxes') if r['name']=='SN2015da')
    conv=float(bright['F14'])/float(bright['L41'])
    with (ROOT/'data'/'clock.csv').open() as f:
        rise,=[r for r in csv.DictReader(f) if r['name']=='SN2015da'
               and r['band']=='W1' and r['source']=='forced']
    rows=[]
    omissions=[]
    for key,a,b in [('fixed',245.,610.),('visit_216',215.69603224,612.29849775),
                    ('visit_315',314.7336879,612.29849775),
                    ('rise',float(rise['a']),float(rise['b']))]:
        # Hold the paired Gaia denominator fixed. Replace only the line term
        # with the interpolated ground luminosity or its individual neighbours.
        if key in fits:
            fit=fits[key]
            end='3' if key=='fixed' else '2'
            ga,gb=[float(fit['total'+i]) for i in ('1',end)]
            la,lb=[float(fit['blend'+i]) for i in ('1',end)]
        else:
            visits=read('paired_rp_visits')
            pair=[min(visits,key=lambda r:abs(float(r['t'])-q)) for q in (a,b)]
            ga,gb=[float(r['G']) for r in pair]
            la,lb=[float(r['blend']) for r in pair]
        assert ga>gb
        def bracket(q, skip=None):
            times=[z for j,z in enumerate(t) if j!=skip]
            lums=[z for j,z in enumerate(L) if j!=skip]
            j=bisect_right(times,q)
            assert 0<j<len(times)
            f=(q-times[j-1])/(times[j]-times[j-1])
            return (1.-f)*lums[j-1]+f*lums[j],lums[j-1:j+1],times[j-1:j+1]
        u,x,t1=bracket(a);v,y,t2=bracket(b)
        scale=rate*conv/(ga-gb)
        shares=[(e-l)*scale for e in x for l in y]
        rows.append(dict(a=a,b=b,first_left=t1[0],first_right=t1[1],last_left=t2[0],last_right=t2[1],
            L41a=u,L41b=v,Ga=ga,Gb=gb,share=(u-v)*scale,bracket_low=min(shares),bracket_high=max(shares),
            interval=key,RP_L41a=la/(rate*conv),RP_L41b=lb/(rate*conv),RP_share=(la-lb)/(ga-gb),
            RP_Gfrac_a=la/ga,RP_Gfrac_b=lb/gb))
        if key in fits:
            assert abs(rows[-1]['RP_share']-float(fits[key]['share_drop']))<1.e-8
            print('Replacing the blend by interpolated published luminosities',rows[-1])
            # Omit each ground spectrum that carries nonzero interpolation
            # weight in turn. All other omissions leave the estimate unchanged.
            for j,phase in enumerate(t):
                if phase not in t1+t2:
                    continue
                early,_,left=bracket(a,j)
                late,_,right=bracket(b,j)
                omissions.append(dict(interval=key,omitted_jd=tab[j]['jd'],omitted_t=phase,
                    first_left=left[0],first_right=left[1],last_left=right[0],last_right=right[1],
                    L41a=early,L41b=late,share=(early-late)*scale))
    save('ground_partition',rows)
    save('ground_omissions',omissions)
if __name__=='__main__':main()
