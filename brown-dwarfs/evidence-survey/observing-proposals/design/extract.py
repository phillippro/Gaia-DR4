"""Optional, uses the complete local survey tree, not needed for the standalone replay."""
from common import *
sources=[]
def get(f):
    path=D.parent/f
    sources.append(dict(parent=f,sha256=sig(path)))
    return read(path)
def extract():
    for f,label in [('results/cd_clock_input.csv','clock'),('spectral/profiles/updated1.csv','published'),
            ('spectral/future_spectra.csv','historic_dates'),('inputs/gravity.csv','published_positions')]:
        save(I/(label+'.csv'),get(f))
    h=get('spectral/crires_headers.csv')
    save(I/'Hband.csv',[keep(r,'dp_id obs_mjd setup pix_snr date published airmass')for r in h])
    x=[keep(r,'extraction held mode rank K_one sd_one')for r in get('results/cd_clock_protected.csv')
              if r['held'] in ('all','common') and r['mode']=='none' and r['extraction'] in
              ('published','standard','d50_s075','nl5','obsFull','ext_wide')]
    save(I/'models.csv',x)
    y=[keep(r,'case profile mixed') for r in get('results/cd_doppler.csv') if r['case']=='joint' or 4.67<float(r['mixed'])<4.69 or 75.8<float(r['mixed'])<76.]
    save(I/'alternative.csv',y)
    z=[keep(r,'data B date E50 N50')for r in get('results/cd_joint_positions.csv')if r['data']=='pub'and r['B']=='0'and r['date']!='difference']
    save(I/'cdsky.csv',z)
    p='spectral/astro/pair.json'
    sources.append(dict(parent=p,sha256=sig(D.parent/p)))
    (I/'cdpair.json').write_bytes((D.parent/p).read_bytes())
    f=[keep(r,'job model date season time rel_e rel_n c_e c_n') for r in get('tables/hostlimits/held_predictions.csv')
       if r['season'] in ('1','2','3') and (r['model'] in ('0','A')or r['job']=='24')]
    assert len(f)==10*3*53
    save(I/'hdeph.csv',f)
    labs=only(get('results/sky_velocity.csv'),key='archive206',case='adapt',tag='arch',working=1)
    save(I/'hd_odds.csv',[keep(labs,'key case kind B0_mid AB_A_mid A0_mid')])
    m=only(get('results/host_continuous.csv'),hd=206893,period='277.59',case='replacement')
    save(I/'hdref.csv',[keep(m,'hd case period mb ma plx upper')])
    fields=[keep(v,'night body mjd science ref standard east north formal_E formal_N table_e table_n diff') for v in get('results/hd206893_fields.csv')]
    save(I/'hd_fields.csv',fields)
    star=only(get('provenance/catalogue/releases3.csv'),source_id=6843672087120107264)
    save(I/'HD_DR3.csv',[keep(star,'source_id ref_epoch ra dec parallax pmra pmdec phot_g_mean_mag')])
    save(I/'sources.csv',sources)
if __name__=='__main__':extract()
