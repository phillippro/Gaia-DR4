"""Extract numeric positions only, not illustrations, from arXiv SVGs.
Match Figure 4 by class, rounded reported tilt and eccentricity in Figure 1. Check
bar endpoints against independently plotted values in Figure 2 of the same paper."""
import re,html
from xml.etree import ElementTree as et
from common import *
from ranks import centered
from scipy.stats import kendalltau
from functools import lru_cache
def lines(path):
    return [el.attrib for el in et.parse(path).getroot().iter() if el.tag.endswith('path') and 'stroke' in el.attrib]
def features():
    # Use the archived digitized measurements when source illustrations are absent.
    files=[Path('../inputs/dai_fig1.svg'), RAW/'fig_ecc_psimin.svg', RAW/'fig2_cosi_psimin.svg']
    if not all(p.is_file() for p in files):
        use=read(RAW/'dai_measurements.csv')
        tags=by(Path('../inputs/dai_labels.csv'))
        assert len(use)==8 and len(tags)==21
        for r in use:
            assert r['tilt_label']==tags[r['host']]['tilt_label']
            assert float(r['e_label'])==float(tags[r['host']]['e_label'])
        write('published_plot_check.csv',use)
        return {r['host']:r for r in use}
    glyphs=defaultdict(str)
    for ch,y in re.findall(r'<use data-text="([^"]*)"[^>]+,([.0-9]+)\)"',Path('../inputs/dai_fig1.svg').read_text()):
        glyphs[float(y)]+=html.unescape(ch)
    tags={}
    for y,s in glyphs.items():
        g=re.fullmatch(r'([<\d]+)°\s+e=([.0-9]+)',s)
        if not g or y>580:continue
        h,=[s for z,s in glyphs.items() if 1.2<z-y<1.6 and len(s)>3]
        tags[h]=(g[1],float(g[2]),'#b2182b' if y<255 else '#e66101' if y<410 else '#08519c')
    assert len(tags)==21
    ps=lines(RAW/'fig_ecc_psimin.svg')
    bs=lines(RAW/'fig2_cosi_psimin.svg')
    def ticks(paths,exp,num,step):
        coords=[float(m[1]) for p in paths if p['stroke']=='#000000' and (m:=re.fullmatch(exp,p['d']))]
        assert len(coords)==num
        k,b=np.polyfit(np.arange(num)*step,coords,1);assert max(abs(np.arange(num)*step*k+b-coords))<.0001
        return lambda x:(float(x)-b)/k
    tilt=ticks(ps,r'M([.\d]+) 44\.22V47\.72',8,10)
    ecc=ticks(ps,r'M48\.99 ([.\d]+)H52\.49',6,.2)
    tilt2=ticks(bs,r'M471\.72715 ([.\d]+)H478\.72715',5,20)
    pts=[];bars=[]
    for p in ps:
        colr=p['stroke']
        if colr not in ('#b2182b','#e66101','#08519c'):continue
        m=re.fullmatch(r'M([.\d]+) ([.\d]+)H([.\d]+)',p['d'])
        n=re.fullmatch(r'M([.\d]+) ([.\d]+)V([.\d]+)',p['d'])
        if m:
            lo,ec,hi=tilt(m[1]),ecc(m[2]),tilt(m[3])
        if n:
            mid=tilt(n[1])
            assert ecc(n[2])-.001<=ec<=ecc(n[3])+.001
            pts.append((colr,ec,mid,lo,hi))
    for p in bs:
        if p['stroke'] not in ('#b2182b','#e66101','#08519c'):continue
        m=re.fullmatch(r'M([.\d]+) ([.\d]+)V([.\d]+)',p['d'])
        if m:bars.append((p['stroke'],tilt2(m[2]),tilt2(m[3])))
    assert len(pts)==len(bars)==21
    vals=[]
    for c,e,d,l,u in pts:
        key,=[h for h,(tag,ee,cc) in tags.items() if cc==c and abs(e-ee)<.005 and
             (d<1 if tag=='<1' else abs(float(tag)-d)<.51)]
        alt,=[v for v in bars if v[0]==c and abs(v[1]-min(l,d))<.001 and abs(v[2]-u)<.001]
        vals.append(dict(host=key,e_label=tags[key][1],tilt_label=tags[key][0],plot_center_deg=round(d,3),
                  fig2_bar_low_deg=round(alt[1],3),bar_left_deg=round(l,3),bar_right_deg=round(u,3),center_outside_bar=int(not l<=d<=u)))
    assert len(set(t['host'] for t in vals))==21
    use=[v for v in vals if v['host'] in by(C/'shortlist.csv')]
    assert len(use)==8
    write('published_plot_check.csv',use)
    return {v['host']:v for v in use}
@lru_cache(None)
def exact(x,y):
    # Histograms use each subset's occupied span to control memory. Rows are
    # doubled centered ranks. Rescale each axis to its coarsest lattice.
    from math import gcd
    from functools import reduce
    gx=reduce(gcd,x);gy=reduce(gcd,y);x=[a//gx for a in x];y=[b//gy for b in y]
    n=len(x)
    # y can be sorted arbitrarily. Sorting x reduces histogram size early.
    prev={0:(0,np.ones(1,dtype='int64'))}
    for k,a in enumerate(x):
        nxt={}
        for mask, (origin,s) in prev.items():
            for j,b in enumerate(y):
                if mask & (1<<j):continue
                new=mask|(1<<j)
                if new not in nxt:
                    avail=[v for j1,v in enumerate(y) if new & (1<<j1)]
                    maxv=sum(t*r for t,r in zip(x,avail))
                    minv=sum(t*r for t,r in zip(x,avail[::-1]))
                    nxt[new]=(minv,np.zeros(maxv-minv+1,dtype='int64'))
                lo,d=nxt[new]
                offset=origin+a*b-lo
                d[offset:offset+len(s)]+=s
        prev=nxt
    start,counts=prev[(1<<n)-1]
    assert counts.sum()==math.factorial(n)
    return np.abs(np.arange(start,start+len(counts))*gx*gy),counts
def exact_test(X,Y):
    x=list(map(int,centered(X)));y=list(map(int,centered(Y)))
    dot=np.dot(x,y);rho=dot/np.sqrt(np.dot(x,x)*np.dot(y,y))
    u,v=exact(tuple(sorted(x)),tuple(sorted(y)))
    return dict(N=len(x),rho=rho,p_exact=v[u>=abs(dot)].sum()/v.sum(),permutations=int(v.sum()))
def main():
    d=features();print('Matched',len(d),'overlapping systems from 21 published labels',flush=True)
    r=build_joint()
    extra=[z for z in d if z not in {t['host'] for t in r} and z!='TOI-1130']
    assert sorted(extra)==['HD 191939','TOI-677','TOI-778']
    outs=[]
    get=meta()
    for z in extra:
        v=get(z)
        v['tilt_min']=d[z]['plot_center_deg'];v['planetary']=None;r.append(v)
    j=[dict(host=t['host'],inner=t['inner'],abs_lambda=t['abs_lambda'],tilt_min=t['tilt_min'],
        source='Dai Fig 4 graphic' if t['host'] in extra else 'Espinoza-Retamal Table B2',
        mass_class='unclassified' if t['host'] in extra else ('below13' if t['planetary'] else 'above13'))for t in r]
    write('extended_pairs.csv',j)
    for title,ss in [('B2_and_three_points',r),('B2_and_three_points_labels_tied',r),('B2_and_three_points_opposite_order',r),
                 ('Dai_precedence',r),('Dai_precedence_no_above13',[t for t in r if t['planetary']!=0]),
                 ('remove_three_heavy_keep_three_unclassified',[t for t in r if t['planetary']!=0]),
                 ('Dai_same_inner_planet',[t for t in r if t['host'] in d])]:
        y=col(ss,'tilt_min')
        if title.startswith('Dai'):y=np.array([d[t['host']]['plot_center_deg'] if t['host'] in d else t['tilt_min'] for t in ss])
        if title.endswith('tied'):y[y<1]=.5
        if title.endswith('opposite_order'):y[y<1]=y[y<1][::-1]
        res=exact_test(col(ss,'abs_lambda'),y);outs.append(dict(case=title,**res));print(title,res,flush=True)
    write('extension_exact.csv',outs)
if __name__=='__main__':main()
