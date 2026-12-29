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
    comp=next(v for v in read('partition') if v['lab']=='reference' and v['interval']=='fixed')
    rate=float(comp['rate'])
    ga,gb=float(comp['total1']),float(comp['total3'])
    bright=read('window_fluxes')[0]
    conv=float(bright['F14'])/float(bright['L41'])
    rows=[]
    for a,b in [(245.,610.),(215.69603224,612.29849775),(314.7336879,612.29849775)]:
        if a!=245.:
            x=read('paired_rp_visits')
            ga,gb=[float(min(x,key=lambda r:abs(float(r['t'])-q))['G']) for q in [a,b]]
        def bracket(q):
            j=bisect_right(t,q)
            assert 0<j<len(t)
            f=(q-t[j-1])/(t[j]-t[j-1])
            return (1.-f)*L[j-1]+f*L[j],L[j-1:j+1],t[j-1:j+1]
        u,x,t1=bracket(a);v,y,t2=bracket(b)
        scale=rate*conv/(ga-gb)
        shares=[(e-l)*scale for e in x for l in y]
        rows.append(dict(a=a,b=b,first_left=t1[0],first_right=t1[1],last_left=t2[0],last_right=t2[1],
            L41a=u,L41b=v,Ga=ga,Gb=gb,share=(u-v)*scale,bracket_low=min(shares),bracket_high=max(shares)))
    print('Replacing the blend by interpolated published luminosities',rows[0])
    save('ground_partition',rows)
if __name__=='__main__':main()
