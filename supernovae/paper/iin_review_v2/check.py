"""Verify table identities and recover the matched-band results from transit and scan fluxes."""
from pathlib import Path
from hashlib import sha256
from statistics import mean, median, stdev
from bisect import bisect
from math import isclose, hypot, sqrt
from itertools import product
import csv
import io
import argparse

ROOT = Path(__file__).resolve().parent
DA, HCC = 'SN2015da','SN2017hcc'
OBJECTS = {DA: (57030.445, .0067, 108), HCC: (58027.4, .0168, 33)}

def read(table, **filters):
    with (ROOT/'data'/(table+'.csv')).open() as fp:
        return [r for r in csv.DictReader(fp) if all(r[k]==str(v) for k,v in filters.items())]

def one(table, **filters):
    row, = read(table, **filters)
    return row

def close(a,b,tol=1e-7):
    assert isclose(float(a),float(b),rel_tol=0,abs_tol=tol),(a,b,tol)

def visits(name):
    t0,z,count = OBJECTS[name]
    points = sorted(((float(r['g_mjd'])-t0)/(1+z), float(r['g_flux']),float(r['g_flux_error']))
                    for r in read('phot',target_name=name))
    assert len(points)==count
    groups=[]
    for item in points:
        if not groups or item[0]-groups[-1][-1][0]>1:
            groups.append([])
        groups[-1].append(item)
    rows=[]
    for group in groups:
        t,f,e=zip(*group)
        s=stdev(f)/sqrt(len(group)) if len(group)>1 else 0.
        rows.append((mean(t),mean(f),max(s,hypot(*e)/len(group))))
    return rows

def interpolate(series,x):
    t,f,e=zip(*series)
    j=bisect(t,x)
    assert 0<j<len(t)
    w=(x-t[j-1])/(t[j]-t[j-1])
    return ((1-w)*f[j-1]+w*f[j], hypot((1-w)*e[j-1],w*e[j]),j-1,j)

def match(name):
    """The ratio uses forced W1 and total G. Keep formal and sampling errors distinct."""
    key=one('clock',name=name,band='W1',source='forced')
    scans=read('forced_visits',name=name,band='W1')
    assert len(scans)==(19 if name==DA else 13)
    a,b=[float(key[x]) for x in ('a','b')]
    ra,rb=([s for s in scans if abs(float(s['phase'])-t)<1e-5][0] for t in (a,b))
    W=float(rb['f'])/float(ra['f'])
    close(W,key['R'])
    close((b-150)/(a-150),key['M150'])
    close(a-(b-a)/(W-1),key['min_d'])
    g=visits(name)
    fa,ea,i,j=interpolate(g,a)
    fb,eb,k,l=interpolate(g,b)
    assert j<k
    R=fb/fa
    close(R,key['g_ratio'])
    C=W/R
    err=C*hypot(float(key['err'])/W,ea/fa,eb/fb)
    # Independent choices of the endpoint fluxes in the two disjoint brackets.
    corners=[W*g[p][1]/g[q][1] for p,q in product([i,j],[k,l])]
    assert min(corners)<=C<=max(corners)
    for h in [0.,0.2*fb,0.7*fb]:
        assert W*(fa-h)/(fb-h)>=C-1e-10
    return dict(name=name,a=a,b=b,G_a_left=g[i][0],G_a_right=g[j][0],G_b_left=g[k][0],
                G_b_right=g[l][0],G_a=fa,G_b=fb,G_ratio=R,W1_ratio=W,C=C,sigma_formal=err,
                bracket_min=min(corners),bracket_max=max(corners),M150=(b-150)/(a-150))

def check_source():
    for fname in ['inventory.csv','sources.csv']:
        with (ROOT/fname).open() as fp:
            rows=list(csv.DictReader(fp))
        for row in rows:
            p=ROOT/'data'/row['file']
            assert sha256(p.read_bytes()).hexdigest()==row['sha256'],p
    assert {r['file'] for r in rows}=={p.name for p in (ROOT/'data').iterdir() if not p.name.startswith('.')}
    print('Verified checksums for',len(rows),'inputs.')

def check_optical():
    phases=read('phases')
    grid=read('optical_days')
    assert len(phases)==len(grid)==1080
    assert len({tuple(r[k] for k in ('start','mid','end')) for r in grid})==1080
    series={n:visits(n) for n in OBJECTS}
    for r,s in zip(phases,grid):
        dates=[int(s[k]) for k in ('start','mid','end')]
        assert dates==[int(r[k]) for k in ('early','middle','late')]
        for n,v in series.items():
            a,b,c=[interpolate(v,t)[0] for t in dates]
            close((b-c)/(a-c),r[n])
            close(r[n],s['D_'+n])
        close(r['difference'],s['D_difference'])
    close(min(float(r['min_gap_mag_010']) for r in grid),.06185195)
    close(min(float(r['mag_bound_to_tie']) for r in grid),.164194899)
    for n,v in series.items():
        for band in 'Ggri':
            s=one('shape',name=n,band=band)
            t=one('optical_comparison',name=n,band=band)
            close(s['ratio'],t['D'])
            close(s['remaining'],t['R'])
        a,b,c=[interpolate(v,x)[0] for x in [245,430,610]]
        for alpha in [.6,1.5]:
            m=[(t,t**(-alpha),0) for t,f,e in v]
            ratio=interpolate(m,610)[0]/interpolate(m,245)[0]
            bound=one('bounds',name=n,alpha=alpha)
            close(ratio,bound['min_ratio'])
            close(c/a/ratio,bound['max_efficiency_ratio'])
        spectra=read('rp_spectra',name=n,model='reference')
        for window in read('rp_windows',name=n,model='reference'):
            q=[float(r['line'])/float(r['g']) for r in spectra
               if float(window['start'])<=float(r['t'])<=float(window['end'])]
            assert len(q)==int(window['N'])
            close(median(q),window['q'])
        assert all(float(r['amp'])<2*float(r['se']) for r in read('rvs_test',name=n))
    print('Recovered 1,080 phase comparisons, wind bounds and six RP medians. Checked all eight D and R pairs and RVS tests.')

def check_ir():
    for floor,p in [(.05,.397616),(.03,.01830)]:
        row=one('test_family',name=DA,band='W1',d=150,floor=floor)
        assert int(row['n_pairs'])==171
        close(row['curve_p'],p,.00001)
    for d,grey,cost in [(34.8,.8811117,2.28249),(53.2,.44997738,19.48861)]:
        r,=[x for x in read('distance',sample='published',D=d) if 518<float(x['t'])<519]
        close(r['W2grey'],grey)
        close(float(r['maxW2'])/float(r['W2']),r['W2limit'])
        close(one('radius_ceiling',floor=.05,cal=.05,D=d)['chi'],cost,.00001)
    q=one('radius_power',name=DA,beta=0,floor=.05)
    close(q['q'],.690434,.000001)
    close(float(q['constant'])-float(q['chi']),16.97,.005)
    mix={r['radius']:r for r in read('w2_mixture',law='ramp',D=53.2,bound=.2,cal=.05,floor=.05)}
    close(mix['power']['q'],.23033,.00001)
    close(float(mix['fixed']['chi'])-float(mix['power']['chi']),1.85,.005)
    print('Checked the echo simulations, surface-brightness bounds, late fits and W2 mixture.')

def main():
    if not __debug__:raise SystemExit('Run without -O to enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='Regenerate the joint result after validation.')
    args=parser.parse_args()
    check_source()
    check_optical()
    check_ir()
    rows=[match(n) for n in OBJECTS]
    fp=io.StringIO()
    out=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
    out.writeheader()
    for r in rows:
        out.writerow({k:format(x,'.10g') if isinstance(x,float) else x for k,x in r.items()})
    target=ROOT/'matched_bands.csv'
    if args.write:
        target.write_text(fp.getvalue())
    assert target.read_text()==fp.getvalue()
    print(fp.getvalue())

if __name__=='__main__':main()
