"""Use only numeric vectors from the public Zenodo notebook. Do not run cells."""
import csv,json,zipfile,re,sys,hashlib
from pathlib import Path
D=Path(__file__).resolve().parent
def extract(file):
    assert hashlib.md5(Path(file).read_bytes()).hexdigest()=='6c418f7ae8e85e5f3f66ebe73b7b22f5'
    with zipfile.ZipFile(file) as src:
        path=next(k for k in src.namelist() if k.endswith('.ipynb') and not k.startswith('__'))
        txt=''.join(json.loads(src.read(path))['cells'][9]['source'])
    def column(tag):
        z=re.search(r'\b'+tag+r'=\[([0-9,.\s-]+)\]',txt).group(1)
        v=[float(s) for s in z.split(',')];assert len(v)==7
        return v
    columns=['MJD','vradB','vradC','vradB_err','vradC_err']
    names=['mjd','Ba','Bb','eBa','eBb']
    with open(D.parent/'inputs'/'gl229_double.csv') as f:q=list(csv.DictReader(f))
    data=[]
    for i,row in enumerate(zip(*map(column,columns))):
        a={k:(v if j==0 else 1.e3*v) for j,(k,v) in enumerate(zip(names,row))}
        assert abs(a['mjd']-float(q[i]['mjd']))<.51/86400.
        assert all(abs(a[k]-float(q[i][k]))<=5.01 for k in names[1:])
        a['utc_nearest_s']=q[i]['UTC'];a['notebook_cell']=9
        a['delta_t_s']=(a['mjd']-float(q[i]['mjd']))*86400.
        a['sigma_differenced']=(a['eBa']**2+a['eBb']**2)**.5
        a['cov_Ba_difference']=-a['eBa']**2
        a['notebook_sigma_differenced']=(a['eBa']**2+1.e3*a['eBb'])**.5
        data.append(a)
    with open(D/'rv_precision.csv','w') as f:
        w=csv.DictWriter(f,list(data[0]));w.writeheader();w.writerows(data)
if __name__=='__main__':extract(sys.argv[1])
