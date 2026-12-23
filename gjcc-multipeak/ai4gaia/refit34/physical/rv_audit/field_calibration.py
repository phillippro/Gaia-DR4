"""Use the same fields and exposure dates as source 3675257498632709248. Exclude target."""
import numpy as np,pandas as pd
from pathlib import Path
from scipy.spatial import cKDTree
from archive_checks import get,tap
def fetch():
    q="SELECT apogee_id, plate, mjd, ra, dec, vhelio,vrelerr,snr,starflag,rv_teff,rv_logg FROM apogeeVisit where plate='5627' and mjd in (55934,56019,56080,56081) and vrelerr>0"
    get('fapo.csv','https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch',dict(cmd=q,format='csv'))
    get('frave.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':'III/283/ravedr6','-c':'190.969198 -08.530288','-c.rd':6,'-out.max':30000,'-out':'ObsID,RAJ2000,DEJ2000,HRV,e_HRV,R,S/N','ObsID':'*1239m08*'})
    for name,sql in [
        ('fgaia1.csv',"select source_id,ra,dec,pmra,pmdec,radial_velocity,radial_velocity_error,rv_chisq_pvalue,rv_nb_transits,rv_renormalised_gof,ruwe,bp_rp,phot_g_mean_mag from gaiadr3.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',190,-8,5)) and radial_velocity_error<1 and rv_nb_transits>=5 and ruwe<1.4 and rv_chisq_pvalue>0.05"),
        ('ga4full.csv',"select source_id,ra,dec,pmra,pmdec,radial_velocity,radial_velocity_error,bp_rp,ruwe from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',190,-8,5)) and radial_velocity_error<2 and ruwe<1.4")]:
        get(name,'https://gea.esac.esa.int/tap-server/tap/sync',dict(tap(sql),MAXREC=30000))

def xyz(ra,dec):
    a,d=np.deg2rad([ra,dec])
    return np.column_stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])

def analyse(dr):
    ga=pd.read_csv('raw/fgaia1.csv',dtype={'source_id':str})
    ga=ga[ga.source_id!='3675257498632709248'].copy().reset_index(drop=True)
    assert len(ga)>1000 and len(ga)<30000
    if dr==4:
        other=pd.read_csv('raw/ga4full.csv',dtype={'source_id':str}).dropna(subset=['pmra','pmdec','ra','dec','radial_velocity'])
        other=other[(other.source_id!='3675257498632709248')&(other.radial_velocity_error<1)].reset_index(drop=True)
        assert 1000<len(other)<30000
        dist,ix=cKDTree(xyz(other.ra,other.dec)).query(xyz(ga.ra+1.5*ga.pmra/3.6e6/np.cos(ga.dec*np.pi/180),ga.dec+1.5*ga.pmdec/3.6e6))
        ga=ga.assign(radial_velocity=other.radial_velocity.to_numpy()[ix])
        ga=ga[dist*206265<.5].reset_index(drop=True)
    def match(v,name):
        ras=ga.ra-16*ga.pmra/3.6e6/np.cos(ga.dec*np.pi/180)
        decs=ga.dec-16*ga.pmdec/3.6e6
        def xyz(ra,dec):
            a,d=np.deg2rad([ra,dec])
            return np.column_stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
        dist,j=cKDTree(xyz(ras,decs)).query(xyz(v.ra,v.dec))
        v=v.assign(sid=ga.source_id.to_numpy()[j],dist=dist*206265.,delta=v.rv-ga.radial_velocity.to_numpy()[j],bp_rp=ga.bp_rp.to_numpy()[j])
        x=v[(v.dist<1)&np.isfinite(v.delta)].copy()
        def factors(key,delta):
            md=np.median(delta); n=len(delta); mad=1.4826*np.median(abs(delta-md))
            return dict(instrument=name,epoch=key,n=n,median_kms=md,scatter_mad_kms=mad,approx_median_error_kms=1.253*mad/np.sqrt(n))
        return [factors(str(k),g.delta) for k,g in x.groupby('date')]+[factors('star_medians',x.groupby('sid').delta.median()),factors('star_medians_bp_rp_0.8_1.6',x[x.bp_rp.between(.8,1.6)].groupby('sid').delta.median())]
    apo=pd.read_csv('raw/fapo.csv',skiprows=1).rename(columns={'vhelio':'rv','mjd':'date'})
    apo=apo[(apo.snr>30)&(apo.vrelerr<.5)&(apo.rv.abs()<500)]
    rave=pd.read_csv('raw/frave.tsv',sep='\t',comment='#',dtype=str)
    rave=rave[rave.ObsID.str.startswith('20')].copy()
    rave['date']=rave.ObsID.str[:8]
    rave.rename(columns={'RAJ2000':'ra','DEJ2000':'dec','HRV':'rv'},inplace=True)
    for f in ['ra','dec','rv','e_HRV','R','S/N']:rave[f]=pd.to_numeric(rave[f],errors='coerce')
    rave=rave[(rave.R>20)&(rave['S/N']>20)&(rave.e_HRV>0)&(rave.e_HRV<3)]
    stats=pd.DataFrame(match(apo,'APOGEE')+match(rave,'RAVE'))
    return stats.assign(reference='DR'+str(dr))
if __name__=='__main__':
    fetch()
    df=pd.concat([analyse(3),analyse(4)])
    print(df.to_string(index=False))
    df.to_csv('field_offsets.csv',index=False,float_format='%.6g')
