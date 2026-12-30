"""Read the data markers of Sappey et al., arXiv:2501.13917 Fig. 20.
Only an auxiliary sensitivity check. The two measured markers are the black ones
at 2020.75 and 2022.55. The third marker is the legend. No orbit curve is used.
"""
import fitz,numpy as np,sys,hashlib,csv,datetime as dt
from pathlib import Path
def pixels(p):
    doc=fitz.open(p);page=doc[35]
    assert len(doc)==38 and 'Figure 20' in page.get_text()
    ref=page.get_images()[0][0]
    pix=fitz.Pixmap(doc,ref)
    print(pix.width,pix.height,pix.n)
    a=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width,pix.n)[:,:,0]
    return a
def run(source):
    sha=hashlib.sha256(Path(source).read_bytes()).hexdigest()
    assert sha=='28347a7455cbf6fdd7515c3f5133f46669385dd02cd900b67001f0ea5c60a044'
    a=pixels(source)
    def yc(r):
        b=a[r-12:r+12,442:466].astype(float)
        return np.mean(np.where(np.sum(b<130,axis=1)>5)[0]+r-12)
    up,dn=yc(3823),yc(4651)
    zero=(up+dn)/2.;vel=10000./(dn-up)
    def xc(x):return np.mean(np.where(np.sum(a[4767:4798,x-24:x+24]<130,axis=0)>5)[0]+x-24)
    l,r=xc(469),xc(3956)
    print('limits',up,dn,l,r)
    assert 825<dn-up<830 and 3485<r-l<3495
    result=[]
    for date,xx in [('2020-09-29',2282),('2022-07-20',2435)]:
        ref=dt.date.fromisoformat(date)
        mjd=(ref-dt.date(1858,11,17)).days+.45
        ys=[];xs=[];heights=[]
        for cutoff in (50,80,100,120):
            b=a[3725:4130,xx-32:xx+32]<cutoff
            # The upper and lower ends of the vertical uncertainty bar.
            q=np.where(b.sum(axis=1)>=2)[0]+3725
            # Determine marker from the wider horizontal extent of the black dot.
            p=np.where(b.sum(axis=1)>=15)[0]+3725
            x=np.where(b.sum(axis=0)>=15)[0]+xx-32
            print(xx,cutoff,len(q),min(q),max(q),p.mean(),x.mean(),(zero-p.mean())*vel,(p.mean()-min(q))*vel,(max(q)-p.mean())*vel)
            assert len(p)>8 and len(x)>8 and len(q)>100
            heights.append([min(q),max(q)]);ys.append(p.mean());xs.append(x.mean())
        y=np.mean(ys);x=np.mean(xs);top,bot=np.mean(heights,axis=0)
        predyr=2000.+40.*(x-l)/(r-l)
        assert abs(2000+(mjd-51544.5)/365.25-predyr)<.05
        result.append(dict(date_UT=date,mjd_approx=mjd,figure_year=predyr,x=x,y=y,top=top,bottom=bot,tick_top=up,tick_bottom=dn,zero=zero,
                   v_rel_mps=(zero-y)*vel,plus=(y-top)*vel,minus=(bot-y)*vel,sigma=vel*(bot-top)/2.,pixel_mps=vel,
                   variant_span_mps=np.ptp(ys)*vel,source='Sappey et al. arXiv:2501.13917 Fig 20 and Table 2',sha256=sha))
    out=Path(__file__).resolve().parents[1]/'inputs'/'kpic_marks.csv'
    with open(out,'w') as f:
        w=csv.DictWriter(f,list(result[0]));w.writeheader();w.writerows(result)
if __name__=='__main__':run(sys.argv[1])

