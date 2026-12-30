"""Verify the old-epoch prediction without pooling duplicate sky positions.

Report the median (and Monte Carlo range) of eight *replicate*
posterior summaries. The medians of estimated quantiles should not
be interpreted as exact quantiles of a mixture of resampled chains.
"""
from ground_view import *
from scipy.special import logsumexp
P=S/'cold/field/clocks'
def rows0(name,nfiles=24,tag='psMain'):
    files=sorted((S/'cold/windows'/tag).glob(name+'_*.csv'))
    assert len(files)==nfiles
    return [r for f in files for r in rd(f)]
def median(q,k):return np.median([n(r,k)for r in q])
def medians(q,cols,spread=()):
    x={}
    for k in cols:
        if k not in q[0]or q[0][k]=='':continue
        v=[n(r,k)for r in q]
        assert all(np.isfinite(v)),k
        x[k]=np.median(v)
        if k in spread:
            x[k+'_lo']=min(v);x[k+'_hi']=max(v)
    return x
def verify():
    d=rows0('contrast')
    post=rows0('orbit')
    p=rows0('predicted')
    assert (len(d),len(post),len(p))==(160,320,133*8)
    unique(d,'key mode rep');unique(post,'key mode step rep')
    unique(p,'key im rep')
    st=by(post,'key mode step rep')
    for k,a in [('input_test',2.e-5),('check',2.e-6),('frame',1.e-5),('pf_test',.0005),('Ccheck',2.e-8)]:check(d,k,a)
    for r in d:
        assert int(r['states'])==8192 and int(r['testN'])==8192
        assert abs(n(r,'post')-n(r,'base')-n(r,'delta'))<1.e-7 and n(r,'expected')==2*n(r,'n')
        assert 0.<n(r,'peak')<.025 and 0.<n(r,'tail')<=1. and n(r,'ess')>1000
        if r['key']=='w33':assert n(r,'outside')<.001
        for flag,key in [('before','base'),('after','post')]:
            t,=st[r['key'],r['mode'],flag,r['rep']]
            assert abs(n(t,'wt')-n(r,key))<1.e-7
    ret=[];orbits=[]
    for lab,g in grouped(d,'key mode'):
        assert len(g)==8
        c='n colors nights first last scale night band field dcr chi expected replicate tail gauss maxnight nighttail meanE meanN delta ess peak base_ess change_half light common chromatic outside mean_r mean_i mean_z mean_y'
        ret.append(dict(**lab,reps=8,state_draws=sum(int(r['states'])for r in g),
             predictive_norm=logsumexp([n(r,'post')for r in g])-logsumexp([n(r,'base')for r in g]),
             **medians(g,c.split(),'chi tail nighttail delta ess meanE meanN'.split())))
    for lab,g in grouped(post,'key mode'):
        for key in ('piA','piB','par','muE','muN','speed','ratio','massA','massB','B1','B2','period','frac','ecc','j'):
            if key+'50'not in g[0]:continue
            row=dict(**lab,term=key)
            for flag in ('before','after'):
                vals=[r for r in g if r['step']==flag];assert len(vals)==8
                q=['05','16','50','84','95']
                y=[median(vals,key+a)for a in q]
                assert np.all(np.diff(y)>=0.)
                row.update({flag+a:v for a,v in zip(q,y)})
                row[flag+'_width']=y[3]-y[1]
                row[flag+'_rms']=np.std([n(v,key+'50')for v in vals],ddof=1)
            if row['before_width']>0.:
                row['width_ratio']=row['after_width']/row['before_width']
                row['shift_sigma']=2.*(row['after50']-row['before50'])/row['before_width']
            orbits.append(row)
    t=[];val=[]
    for key in ('w23','w30','w33'):
        base=P if key=='w30'else P/'deep'
        data=[r for r in rd(base/'corrected.csv') if r['key']==key]
        dest={r['im']:r for r in data}
        assert len(dest)==len(data)
        test=[r for r in rd(base/'residuals.csv') if r['key']==key]
        assert all(r['id']!=data[0]['id']for r in test)
        assert len(test)==sum(int(r['nref'])for r in data)
        for v in rd(base/'validation.csv'):
            if v['key']==key:
                q=[r for r in test if v['band']in ('*',r['band']) and
                     (v['control']=='all'or v['control']=='red'and n(r,'color')>=1.1 or v['control']=='faint'and n(r,'noise')>=20.)]
                loc=np.abs([[n(r,'whE'),n(r,'whN')]for r in q])
                assert len(q)==n(v,'n') and abs(np.median(loc)/.67449-n(v,'sigma'))<1.e-6
                val.append(v)
        for lab,g in grouped([r for r in p if r['key']==key],'im'):
            assert len(g)==8 and len({r['mjd']for r in g})==1
            v=dest[lab['im']];assert g[0]['mjd']==v['mjd']
            for r in g:
                for axis in 'EN':
                    assert abs(n(r,'obs'+axis)-n(r,axis)-n(r,'delta'+axis))<1.e-6
                    assert n(r,'sig'+axis)>n(r,'sky'+axis)>0.
            row=dict(key=key,im=lab['im'],band=v['band'],mjd=v['mjd'],nref=v['nref'],target=v['id'])
            row.update(medians(g,'t obsE obsN E N deltaE deltaN skyE skyN sigE sigN cov s0 s1'.split(),['E','N']))
            t.append(row)
    assert len(t)==133
    output('plate_prediction',ret);output('plate_orbit',orbits)
    output('plate_exposures',sorted(t,key=lambda r:(r['key'],r['mjd'])));output('plate_calibration',val)
if __name__=='__main__':verify()
