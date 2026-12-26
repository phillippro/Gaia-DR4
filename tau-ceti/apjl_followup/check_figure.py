"""Check the three time series via PDF polygons and all minor ticks.

This checks coordinate extraction and panel ordering from an independent
representation of the SAME figure, not a second astronomical data set.
"""
from pathlib import Path
from hashlib import sha256
import fitz
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parent
PIN='4bacf652983e2cf640bdacfd810cb98ff32e9ec81a5205826faa91c501a16639'
URL='https://arxiv.org/pdf/astro-ph/0604502'
def run():
    pdf=R/'tmp/Hekker.pdf'
    assert sha256(pdf.read_bytes()).hexdigest()==PIN
    points=pd.read_csv(R/'out/lick_fig1.tsv',sep='\t')
    doc=fitz.open(str(pdf))
    results=[]
    for sheet,page in enumerate([2,5],start=1):
        dr=doc[page].get_drawings()
        ds=[d['rect'] for d in dr]
        starts=[i for i,r in enumerate(ds) if r.width>134 and r.height<.01]
        for panel,idx in enumerate(starts[::2],start=1):
            j=starts[2*panel] if 2*panel<len(starts) else len(ds)
            a=ds[idx]
            b=ds[starts[2*panel-1]]
            xpos=sorted(r.x0 for r in ds[idx:j] if abs(r.y1-a.y0)<.01 and r.width<.01 and .77<r.height<1.82)
            ypos=sorted([r.y0 for r in ds[idx:j] if abs(r.x1-b.x1)<.01 and r.height<.01 and 1.27<r.width<2.81],reverse=True)
            assert len(xpos)==25 and len(ypos)==21,(sheet,panel,len(xpos),len(ypos))
            x=np.polyfit(xpos,np.arange(300,2701,100),1)
            y=np.polyfit(ypos,np.arange(-50,51,5),1)
            marks=[r for d,r in zip(dr[idx:j],ds[idx:j]) if d['type']=='f' and 2.85<r.width<3.05]
            bars=[r for r in ds[idx:j] if a.x0<r.x0<a.x1 and r.width<.01 and r.height>2.5 and b.y0-.01<=r.y0<r.y1<=a.y0+.01]
            ref=points[(points.sheet==sheet)&(points.panel==panel)]
            assert len(ref)==len(marks)
            jd=np.array([np.polyval(x,(r.x0+r.x1)/2)+2451000 for r in marks])
            rv=np.array([np.polyval(y,(r.y0+r.y1)/2) for r in marks])
            er=[]
            for r in marks:
                q=[t for t in bars if abs(t.x0-(r.x0+r.x1)/2)<.02 and abs(t.y1+t.y0-r.y0-r.y1)<.09]
                er.append(-q[0].height*y[0]/2 if len(q)==1 else np.nan)
            results.append(dict(HIP=ref.HIP.iloc[0],page=page+1,panel=panel,n=len(ref),
                         n_error=int(np.isfinite(er).sum()),max_dJD=np.max(abs(jd-ref.JD.values)),
                         max_dv=np.max(abs(rv-ref.rv.values)),max_de=np.nanmax(abs(er-ref.err.values))))
    tab=pd.DataFrame(results)
    print(tab.max().round(4))
    subset=tab[tab.HIP.isin([68895,83000,112724])]
    print(subset.round(4).to_string(index=False))
    assert (subset.n==subset.n_error).all() and subset.n.sum()==53
    assert tab.max_dJD.max()<.6 and tab.max_dv.max()<.05 and tab.max_de.max()<.04
    tab.to_csv(R/'out/figure_audit.tsv',sep='\t',index=False,float_format='%.6g')
if __name__=='__main__':run()
