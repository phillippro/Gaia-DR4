"""Deterministic list of differential comparison stars for three fields."""
from ground_data import *
def main():
    fields=rd(D/'field/cohosts.csv')
    v=[]
    for key in ['w23','w30','w33']:
        row=next(r for r in rd(P/'targets.csv')if r['key']==key)
        center=next(r for r in fields if r['source_id']==row['a_id'])
        def sep(x,y=center):
            return 3600.*np.hypot((float(x['ra'])-float(y['ra']))*np.cos(np.deg2rad(float(y['dec']))),float(x['dec'])-float(y['dec']))
        def ok(x):
            if x['source_id']in set(MAP.values()):return False
            if not 25.<sep(x)<198. or not (14.<float(x['phot_g_mean_mag']or 99.)<17.8):return False
            if float(x['ruwe']or 1.)>1.3 or float(x['ipd_frac_multi_peak']or 0.)>3.:return False
            return min(sep(x,y)for y in fields if y!=x)>8.
        q=sorted((x for x in fields if ok(x)),key=lambda x:float(x['phot_g_mean_mag']))[:5]
        for site,x in zip('EFGHI',q):
            u='https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20'+'%20'.join('%.8f'%float(x[k])for k in ('ra','dec'))+'%200.0011&NOBS_MIN=5&FORMAT=CSV'
            v.append(dict(key=key,site=site,url=u,id=x['source_id'],dist=sep(x),
                          min_sep=min(sep(x,y)for y in fields if y!=x),mag=x['phot_g_mean_mag'],ruwe=x['ruwe']))
        print(key,len(q))
    save(U/'reference_queries.csv',v)
if __name__=='__main__':main()
