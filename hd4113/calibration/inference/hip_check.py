"""Compare the Hipparcos-2 input against ESA and the original 1997 reduction.
No observation from the 1997 catalogue is put into an orbit likelihood.
"""
import argparse,csv,json,hashlib,re,zipfile
import numpy as np
from predictions import barycentric,take,read,stats,WORK,q,REFERENCE
from frame import tangent,PERSPECTIVE
from model import ROOT,DIR,EPOCH
from astropy.table import Table
HOME=WORK/'hip2'
URL='https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true'
H1='https://hipparcos-tools.cosmos.esa.int/cgi-bin/HIPcatalogueSearch.pl?hipiId=3391'
def read1():
    text=(HOME/'hip1.html').read_text()
    head=np.array([float(re.search('IH'+str(i)+r'\s+:\s+(\S+)',text)[1]) for i in range(1,10)])
    assert head[0]==3391 and head[7]==5
    rows=[s.split('|') for s in text.splitlines() if re.match(r'^\s*\d+\|[NnFf]\|',s)]
    assert len(rows)==head[8]==58 and all(r[1] in ('F','N') for r in rows)
    data=np.array([[float(v.strip() or '0') for v in r[2:10]] for r in rows])
    groups=np.array([int(r[0]) for r in rows])
    X=data[:,[0,1,3,4,2]]
    cov=np.diag(data[:,6]**2)
    for key in np.unique(groups):
        ix=np.where(groups==key)[0]
        if len(ix)==1:continue
        a,b=ix
        assert data[a,7]==data[b,7] and rows[a][1]!=rows[b][1]
        cov[a,b]=cov[b,a]=data[a,7]*data[a,6]*data[b,6]
    dt=(X[:,:2]*X[:,2:4]).sum(1)/(X[:,:2]**2).sum(1)
    assert abs((dt[:,None]*X[:,:2])-X[:,2:4]).max()<.00025
    return head[[2,3,5,6,4]],X,dt,data[:,5],cov,groups
def archive(*, compare_project=True):
    with zipfile.ZipFile(HOME/'hip2_java.zip') as z:
        name='ResRec_JavaTool_2014/H003/H003391.d'
        assert name in z.namelist()
        raw=z.read(name) # ZipFile verifies the stored CRC-32
    (HOME/'H003391.d').write_bytes(raw)
    import io
    rows=np.loadtxt(io.BytesIO(raw))
    n_good=np.count_nonzero(rows[:,6]>0)
    assert n_good==len(rows)==97
    good=rows[rows[:,6]>0]
    A=np.c_[good[:,3:5],good[:,3:5]*good[:,1,None],good[:,2]]
    beta=np.linalg.lstsq(A/good[:,6,None],good[:,5]/good[:,6],rcond=None)[0]
    assert max(abs(beta))<.002
    item=dict(source=URL,member=name,sha256=hashlib.sha256(raw).hexdigest(),n_total=len(rows),
              n_good=n_good,n_orbits=len(np.unique(good[:,0])),refit=beta.tolist())
    project=ROOT/'HD4113_hip2.abs'
    if compare_project and project.exists() and project.resolve()!=(HOME/'public/HD4113_hip2.abs').resolve():
        supplied=np.loadtxt(project,skiprows=1)[:,1:]
        # The two distributions have different within-orbit order. Match on
        # orbit and scan direction, then formal error for tied directions.
        def ordered(x):return x[np.lexsort((x[:,5],x[:,6],x[:,3],x[:,4],x[:,0]))]
        assert len(supplied)==n_good
        delta=ordered(good)-ordered(supplied)
        assert np.max(abs(delta[:,[0,3,4]]))==0 and np.max(abs(delta[:,5]))<.12
        print('maximum |Java minus project| after matching',np.max(abs(delta),axis=0),flush=True)
        item.update(match_keys=['IORB','SPSI','CPSI','SRES','RES'],max_difference=np.max(abs(delta),axis=0).tolist(),
                    identical=bool(np.array_equal(ordered(good),ordered(supplied))))
    manifest='provenance.json' if compare_project else 'public_provenance.json'
    (HOME/manifest).write_text(json.dumps(item,indent=2)+'\n')
    public=HOME/'public';public.mkdir(exist_ok=True)
    with (public/'HD4113_hip2.abs').open('w') as f:
        print('JD IORB EPOCH PARF CPSI SPSI RES SRES',file=f)
        for r in good:
            print(2451545+(r[1]-8.75)*365.25,*r,file=f)
    assert np.array_equal(good,np.loadtxt(public/'HD4113_hip2.abs',skiprows=1)[:,1:])
    return item
def read2():
    row=np.genfromtxt(DIR/'hipcat.csv',names=True,delimiter=',')
    ref=[row[k] for k in ['ra','dec','pm_ra','pm_de','plx']]
    _,tag,dt,pf,pe,pn,y,s=np.loadtxt(ROOT/'HD4113_hip2.abs',skiprows=1).T
    return ref,np.c_[pe,pn,dt*pe,dt*pn,pf],dt,y,np.diag(s**2),tag
def check(case):
    assert 'nohip' in case and not stats(case)['input']['hip']
    d=read(case)
    center=Table.read(EPOCH,format='votable')[0]
    def relative(ref):
        return np.array([*tangent(*ref[:2],center['ra0'],center['dec0'],*ref[2:4]),ref[4]])
    result={'case':case,'source1':H1}
    for key,(ref,X,dt,y,C,groups) in [('H1',read1()),('H2',read2())]:
        W=np.linalg.solve(C,X).T;V=np.linalg.inv(W@X);B=V@W
        r=relative(ref)
        t=(dt-26.25)/(1+5.063*PERSPECTIVE*23.84*(dt-26.25))
        design=np.column_stack([X[:,:2],X[:,:2]*t[:,None],X[:,4]])
        pars=np.column_stack([d[k] for k in ['east','north','pmra','pmdec','parallax']])
        predicted=pars@design.T
        for i in range(0,len(pars),384):
            part=take(d,slice(i,i+384))
            star=barycentric(part,2451545+(dt-8.75)*365.25)[:,:,0,:2][:,:,::-1]*part['parallax'][:,None,None]
            predicted[i:i+384]+=np.einsum('ijk,jk->ij',star,X[:,:2])
        residual=y+X@r-predicted
        # Five freely fitted offsets absorb static frame differences in each reduction.
        z=residual@B.T
        err=residual-z@X.T
        chi=np.sum(np.linalg.solve(C,err.T).T*err,axis=1)
        resid=y-X@(B@y)
        result[key]=dict(n=len(y),n_orbits=len(set(groups)),dof=len(y)-5,refit=(B@y).tolist(),
             formal_gls_error=np.sqrt(np.diag(V)).tolist(),residual_chi2_catalog=float(resid@np.linalg.solve(C,resid)),
             raw_minus_nohip=q(z),shape_chi2=q(chi),local_sky_solution=(r+B@y).tolist())
    result['H1_minus_H2_raw']=(np.array(result['H1']['local_sky_solution'])-result['H2']['local_sky_solution']).tolist()
    for name in ['H1','H2']:
        r=result[name];print(name,'n',r['n'],'refit',np.round(r['refit'],4),'shape chi2',np.round(r['shape_chi2'],2))
    print('H1-H2 uncorrected',np.round(result['H1_minus_H2_raw'],4))
    (HOME/(case+'_comparison.json')).write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--archive',action='store_true');p.add_argument('--case')
    args=p.parse_args()
    if args.archive:archive()
    if args.case:check(args.case)
