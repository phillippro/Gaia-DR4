"""Second, disjoint calibration using lower-RUWE sources.
This is a sensitivity check on optics and apparent photocentre shifts.
It does not provide an unselected null population for membership tests.
"""
from psf_sample import *
from psf_prepare import extract
def select_quiet():
    target={x['key']:x for x in rd(P/'targets.csv')}
    used={x['source_id']for x in rd(W/'psf_stars.csv')}
    for r in target.values():used.update((r['a_id'],r['b_id']))
    out=[];calls=[]
    for code,n,k in [('A33',32,4),('B33',32,4),('A34',16,2)]:
        tab=rd(W/f'psf{code}.csv')
        origin=target['w'+code[1:]][code[0].lower()+'_id']
        r0,=[v for v in tab if v['source_id']==origin]
        options=[]
        for t in tab:
            if t['source_id']in used or t['ipd_frac_multi_peak']!='0' or t['unreliable_astrometry']!='false':continue
            if not t['ruwe']or float(t['ruwe'])>=1.35:continue
            d=sep(t,r0)
            m=float(t['phot_g_mean_mag'])-float(r0['phot_g_mean_mag'])
            c=m-float(t['phot_rp_mean_mag'])+float(r0['phot_rp_mean_mag'])
            z=math.sqrt((d/(.65 if code=='A34'else 1.))**2+(m/.75)**2+(c/.23)**2)
            options.append(dict(field=code,distance=d,dmag=m,dcol=c,metric=z,**t))
        options.sort(key=lambda r:r['metric'])
        g=options[:n];assert len(g)==n
        for i,r in enumerate(g):r['order']=i;used.add(r['source_id'])
        out.extend(g)
        for i in range(0,n,k):
            ids=','.join(r['source_id']for r in g[i:i+k])
            url='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_IMAGE&RELEASE=Gaia+DR4&ID='+ids+'&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
            calls.append(dict(file=f'quiet_{code}_{i//k:02d}.vot',ids=ids,url=url))
    assert len(out)==80 and len(calls)==24
    save(W/'quiet_stars.csv',out)
    save(W/'quiet_calls.csv',calls)
def run(partial):
    stars={s['source_id']:s for s in rd(W/'quiet_stars.csv')}
    done=[]
    for r in rd(W/'quiet_calls.csv'):
        f=P/'data'/'windows'/r['file']
        if not f.is_file()and partial:continue
        report=W/(r['file'][:-4]+'.csv')
        if not report.exists() or f.stat().st_mtime>report.stat().st_mtime:extract(r,stars)
        done.extend(rd(report))
    if done:save(W/'quiet_retrieval.csv',done)
    print(len(done),sum(int(g['clean'])for g in done),sum(int(g['windows'])for g in done))
    if not partial:assert len(done)==80
if __name__=='__main__':
    import sys
    if '--choose'in sys.argv:select_quiet()
    else:run('--partial'in sys.argv)
