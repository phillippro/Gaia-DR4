"""Recover approximate relative velocities and Julian dates from Hekker et al. Fig. 1.

Parse the known vector geometry as text. No PostScript or TeX is executed.
An existing numerical result is sufficient for the offline science scripts.
"""
from pathlib import Path
from hashlib import sha256
import re,tarfile,argparse,io
import numpy as np
import pandas as pd

R=Path(__file__).resolve().parent
OUT=R/'out'
URL='https://arxiv.org/src/astro-ph/0604502'
PIN='8838a51495f57d7d556bad1d2d4881a536e576ac0e63fc15002f74c2308526f2'
def panel(axis,marks):
    # Bottom and right tick marks alternate in length. Positions and units
    # are read from the two common sets of printed labels.
    x=np.array([int(a) for a,b in re.findall(r'(\d+) (\d+) M 0 6\d R D',axis)])
    y=np.array([int(b) for a,b in re.findall(r'(\d+) (\d+) M -101 0 R D',axis)])
    assert len(x)==len(y)==5 and np.all(np.diff(x)>0) and np.all(np.diff(y)>0)
    px=np.polyfit(np.arange(500,2501,500),x,1)
    py=np.polyfit(np.arange(-40,41,20),y,1)
    assert np.max(abs(np.polyval(px,np.arange(500,2501,500))-x))<.75
    assert np.max(abs(np.polyval(py,np.arange(-40,41,20))-y))<.75
    part=marks.split('30 setlinewidth')[0]
    xy=np.array(re.findall(r'(\d+) (\d+) M Z',part),float)
    bar=np.array(re.findall(r'(\d+) (\d+) M 0 (\d+) R D',part),float)
    if len(xy)!=len(bar):
        # HIP 33914 has a clipped error bar with no marker. Do not impute it.
        assert set(bar[:,0])-set(xy[:,0])=={4155.}
        bar=bar[bar[:,0]!=4155]
    assert len(xy)==len(bar)
    assert np.array_equal(bar[:,0],xy[:,0])
    centred=np.abs(bar[:,1]+.5*bar[:,2]-xy[:,1])<=.51
    if not centred.all(): print("Edge bars",[list(r) for r in bar[~centred]])
    return pd.DataFrame(dict(JD=2451000.+(xy[:,0]-px[1])/px[0],
                 rv=(xy[:,1]-py[1])/py[0],err=np.where(centred,.5*bar[:,2]/py[0],np.nan),
                 jd_step=1/px[0],rv_step=1/py[0]))

def decode(src):
    a=src.read_bytes()
    assert sha256(a).hexdigest()==PIN
    with tarfile.open(fileobj=io.BytesIO(a)) as tar:
        def get(name):
            m=tar.getmember(name)
            assert m.isfile() and m.size<400000
            return tar.extractfile(m).read().decode('latin1')
        tex=get('aastablestarsfinal.tex')
        loc={}
        for line in tex.split(r'\label{tab1}')[1].split(r'\end{tabular}')[0].splitlines():
            if r'\object{HIP' not in line or line.lstrip().startswith('%'):continue
            cols=line.split('&')
            hip=int(re.search(r'\d+',cols[0])[0])
            def sex(x):
                a,b,c=map(float,x.replace('$','').replace('+','').replace('-','').split())
                return (-1 if '-' in x else 1)*(a+b/60+c/3600)
            loc[hip]=dict(RA2000=15*sex(cols[2]),Dec2000=sex(cols[3]))
        assert len(loc)==34
        tab=tex.split(r'\label{tab2}')[1].split(r'\end{tabular}')[0]
        refs=[]
        for line in tab.splitlines():
            if r'\object{HIP' not in line or line.lstrip().startswith('%'):continue
            parts=line.split('&')
            hip,hd=[int(re.search(r'\d+',x)[0]) for x in parts[:2]]
            e,n,span,sig=map(float,parts[2:6])
            refs.append(dict(HIP=hip,HD=hd,n=int(n),span=span,sd=sig,mean_e=e,**loc[hip]))
        assert len(refs)==34
        obs=[]
        for j,name in enumerate(['constantsv1test0.eps','constantsv2test1.eps']):
            chunks=' '.join(get(name).split()).split('10 setlinewidth ')
            assert len(chunks)-1==[21,13][j]
            for i,(axis,pts) in enumerate(zip(chunks,chunks[1:])):
                d=panel(axis,pts)
                row=refs[len(obs)]
                d['HIP']=row['HIP']
                d['HD']=row['HD']
                d['sheet']=j+1
                d['panel']=i+1
                d['ordinal']=np.arange(1,len(d)+1)
                row.update(got=len(d),dspan=np.ptp(d.JD.values)-row['span'],
                     dsd=np.std(d.rv.values)-row['sd'],dsd1=np.std(d.rv.values,ddof=1)-row['sd'],
                     derror=d.err.mean()-row['mean_e'])
                obs.append(d)
    a=pd.DataFrame(refs)
    total=pd.concat(obs,ignore_index=True)
    return a,total
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path,nargs='?',default=R/'tmp/Hekker.tar')
    parser.add_argument('--check-only',action='store_true')
    args=parser.parse_args()
    a,total=decode(args.source)
    print(a.round(3).to_string(index=False))
    print('Total',len(total),a.n.sum())
    assert list(a[a.n!=a.got].HIP)==[33914]
    for key,t in [('digitization',a),('lick_fig1',total)]:
        value=t.to_csv(sep='\t',index=False,float_format='%.10f',lineterminator='\n')
        file=OUT/(key+'.tsv')
        if args.check_only: assert file.read_text()==value
        else: file.write_text(value)
if __name__=='__main__':main()
