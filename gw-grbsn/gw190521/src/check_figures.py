"""Compare the four release ZIP files to the data actually drawn by Matplotlib.

Renders in memory without changing figures or tables. Numeric tolerances allow
rounding of exported text. PDF file matches depend on the rendering environment.
"""
import csv,io,json,zipfile
import numpy as np
from matplotlib.container import ErrorbarContainer
from matplotlib.patches import Ellipse
import figures as f
from figure_data import OUT,P

def get(num,file):
    with zipfile.ZipFile(OUT/f'fig{num}.zip') as z:
        note=z.read('ReadMe.txt').decode('ascii')
        assert file+'.csv' in note
        return list(csv.DictReader(io.StringIO(z.read(file+'.csv').decode('ascii'))))

def vals(records,key):
    return np.array([float(r[key]) for r in records])

def close(x,y):
    np.testing.assert_allclose(np.asarray(x,float),np.asarray(y,float),rtol=1.e-9,atol=1.e-9)

def markers(ax):
    blocks=[]
    for artist in ax.containers:
        if not isinstance(artist,ErrorbarContainer):continue
        data,_,bars=artist.lines
        x,y=(np.asarray(v,float) for v in data.get_data())
        v=np.array(bars[0].get_segments())
        if len(x)==0:continue
        close(v[:,0,0],x)
        close(v[:,1,0],x)
        close(v[:,:,1].mean(axis=1),y)
        blocks.append(np.column_stack([x,y,(v[:,1,1]-v[:,0,1])/2]))
    return np.vstack(blocks)

def compare_dots(ax,records,keys):
    x=markers(ax);y=np.column_stack([vals(records,k) for k in keys])
    close(x[np.argsort(x[:,0])],y[np.argsort(y[:,0])])
    return len(y)

def check_flux(a,b):
    pts=get(1,'photometry')
    n=compare_dots(a,pts,['day','flux','error'])
    stats=get(1,'comparison')[0]
    x=vals(pts,'weight')
    y=vals(pts,'flux')
    for name,mask in [('reference',x<0),('peak',x>0)]:
        close(abs(x[mask])@y[mask],float(stats[name]))
        assert any(np.allclose(t.get_ydata(),float(stats[name])) for t in a.lines)
    close(x@y,float(stats['observed']))
    close(b.lines[0].get_ydata(),float(stats['observed']))
    band=b.patches[0].get_xy()[:,1]
    close([band.min(),band.max()],float(stats['observed'])+np.array([-1.,1.])*float(stats['error']))
    curves=get(1,'limits')
    for i,k in [(1,'bound48'),(2,'bound46')]:
        close(b.lines[i].get_xdata(),vals(curves,'mass_distance'))
        close(b.lines[i].get_ydata(),vals(curves,k))
    close(b.collections[-1].get_offsets()[0],list(map(float,[stats['mass_distance'],stats['bound48']])))
    return dict(photometry=n,points_per_curve=len(curves))

def check_color(a,b):
    values=get(2,'pairs')
    n=compare_dots(a,values,['r_day','value','se'])
    c=get(2,'color')[0]
    num=lambda k:float(c[k])
    close(b.lines[0].get_data(),[[num('delta_g')],[num('delta_r')]])
    for i,k in enumerate(['eta','eta_dust'],start=1):
        ln=b.lines[i]
        close(ln.get_ydata(),ln.get_xdata()*num(k))
    path=b.collections[0].get_paths()[0].vertices
    close(abs(path[:,1]-path[:,0]*num('eta')),num('cap'))
    cov=np.array([[num('var_g'),num('cov_rg')],[num('cov_rg'),num('var_r')]])
    ellipses=[p for p in b.patches if isinstance(p,Ellipse)]
    assert len(ellipses)==2
    for artist,q in zip(ellipses,[.95,.68]):
        close(artist.center,[num('delta_g'),num('delta_r')])
        theta=np.deg2rad(artist.angle)
        m=np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
        diagonal=np.diag(np.square([artist.width,artist.height])/(-8*np.log1p(-q)))
        close(m@diagonal@m.T,cov)
    return dict(pairs=n,ellipses=len(ellipses))

def check_rise(a,b):
    pt=get(3,'rise')
    n=compare_dots(a,pt,['day','change','display_error'])
    green=vals([r for r in pt if r['band']=='g'],'day')
    mid=float(pt[-1]['day'])
    bracket=[max(green[green<mid]),min(green[green>mid])]
    close(a.lines[2].get_xdata(),mid)
    np.testing.assert_allclose(a.lines[3].get_xdata(),bracket,atol=6.e-7,rtol=0.)
    v=get(3,'predictions')
    for i,key in enumerate(['flare','point','binary']):
        points=[p for p in v if p['model']==key]
        close(b.lines[i].get_xdata(),vals(points,'G'))
        close(b.lines[i].get_ydata(),vals(points,'density'))
    close(b.lines[3].get_xdata(),float(pt[-1]['flux']))
    return dict(samples=n,densities=len(v))

def check_gap(a,b):
    series=get(4,'model')
    close(a.lines[0].get_xdata(),vals(series,'day'))
    close(a.lines[0].get_ydata(),vals(series,'r_excess'))
    markers=[r for r in series if r['ztf']=='1']
    close(a.collections[0].get_offsets(),np.column_stack([vals(markers,'day'),vals(markers,'r_excess')]))
    ann=get(4,'gap')[0]
    close(a.texts[-1].xy,[float(ann['t_peak']),float(ann['peak_r_excess'])])
    pairs=get(4,'sources')
    for i,r in enumerate(pairs):
        close(b.collections[3*i+1].get_offsets()[0,0],float(r['upper']))
        close(b.collections[3*i+2].get_offsets()[0,0],float(r['fitted']))
    return dict(model_samples=len(series),epoch_markers=len(markers),source_pairs=len(pairs))

def verify():
    details={}
    def draw(fig,name):
        checks={'flux':check_flux,'colour':check_color,'rise':check_rise,'gap':check_gap}
        results=checks[name](*fig.axes)
        mem=io.BytesIO()
        fig.savefig(mem,format='pdf',metadata={'CreationDate':None,'ModDate':None})
        results['byte_match_pdf']=mem.getvalue()==(P/'figures'/(name+'.pdf')).read_bytes()
        details[name]=results
        f.plt.close(fig)
    old=f.finish
    try:
        f.finish=draw
        f.main_flux();f.colour();f.rise();f.gap()
    finally:
        f.finish=old
    with (OUT/'tab1.txt').open() as stream:tab=list(csv.DictReader(stream,delimiter='\t'))
    forecasts=f.rows('forecasts.csv',f.RES)
    assert len(tab)==len(forecasts)==8
    for t,u in zip(tab,forecasts):
        for k,v in t.items():assert v==u[k]
    details['table_rows']=len(tab)
    return details

if __name__=='__main__':print(json.dumps(verify(),indent=2,sort_keys=True))
