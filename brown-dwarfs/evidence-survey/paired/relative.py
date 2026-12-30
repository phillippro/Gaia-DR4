"""Select measurements with an epoch and reference body for paired fits.
'hold' and 'published' rows are never combined with the fresh extractions.
"""
from imaging import *
def rows():
    visits=[]
    def add(key,cam,epoch,rho,pa,sr,st,where,source):
        t=Time(epoch,scale='utc') if isinstance(epoch,str) else Time(epoch,format='mjd',scale='utc')
        visits.append(dict(key=key,cam=cam,t=t.tcb.jd-JD,mjd=t.mjd,sep=rho,pa=pa,sigma_r=sr,sigma_t=st,use=where,source=source))
    with open(P/'hst_visits.csv') as f:
        for r in csv.DictReader(f):
            add(r['key'],r['cam'],*map(float,[r[k] for k in ('mjd','sep','pa','sigma_r','sigma_t')]),'core','hst_positions.csv')
    if (P/'wfc_visits.csv').exists():
        for r in csv.DictReader(open(P/'wfc_visits.csv')):
            add(r['key'],r['cam'],*map(float,[r[k] for k in ('mjd','sep','pa','sigma_r','sigma_t')]),r['use'],'wfc_positions.csv')
    def polar(k,c,t,r,p,s,a,where,u):
        add(k,c,t,r,p,s,r*np.deg2rad(a),where,u)
    p='https://doi.org/10.1088/0004-6256/148/6/129'
    polar('j1520','SpeX','2006-04-08',1174,27.1,16,.7,'core',p)
    polar('j1520','SpeXoriginal','2006-04-08',1174,152.9,16,.7,'hold','https://arxiv.org/pdf/astro-ph/0611697#page=32')
    polar('j1520','WFC3paper',55378.17,1200,29.65,10,.70,'published',p)
    p='https://arxiv.org/pdf/astro-ph/0608143#page=24'
    for d,r,s,a,b in [('2003-03-23',1040,40,145,2),('2004-08-09',990,90,144,3),('2004-08-10',990,140,142,3)]:
        # Image handedness not established for SpeX. Keep both orientations held out.
        polar('j1707','SpeXprinted',d,r,a,s,b,'hold',p)
        polar('j1707','SpeXflipped',d,r,180-a,s,b,'hold',p)
    p='https://doi.org/10.1088/0004-637X/767/2/110'
    polar('j0915','Pope',53399.50,738.6,26.89,.15,.01,'hold',p)
    polar('j0915','PopeQuadrant',53399.50,738.6,206.89,.15,.01,'hold',p)
    polar('j1707','Pope',53433.84,1009.5,34.9,1.,.05,'hold',p)
    p=P.parents[3]/'gaia-imaging-20261224'/'input'/'wide_relative.csv'
    for x in csv.DictReader(open(p)):
        k=x['key']
        if k not in ('g203','futau','delorme','hd221356'):continue
        r,a,s,b=[float(x[n]) for n in ('sep_mas','pa_deg','err_sep_mas','err_pa_deg')]
        # Delorme imaging references the close-pair barycentre. The Gaia
        # source can be an unresolved, time-variable photocentre.
        pad=np.hypot(.002*r,2.)
        add(k,x['instrument'],x['epoch'],r,a,np.hypot(s,pad),np.hypot(r*np.deg2rad(b),pad),
            'hold' if k=='delorme' else 'core','gaia-imaging-20261224/input/wide_relative.csv')
    return visits
if __name__=='__main__':save(P/'input'/'images.csv',rows())
