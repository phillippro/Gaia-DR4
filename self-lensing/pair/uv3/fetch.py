"""Acquire public archive data for the two self-lensing candidates."""
from pathlib import Path
import requests, concurrent.futures
targets={52869343:(5583084926455785728,102.0736422,-33.0178583),63082902:(668547707285277440,117.99048135,18.12637642)}
base=Path("raw")
base.mkdir(exist_ok=True)
def get(job):
    name,u,params=job
    p=base/name
    if p.exists():return
    try:
        r=requests.get(u,params=params,timeout=75)
        print(name,r.status_code,len(r.content),r.content[:45],flush=True)
        if r.ok and r.content[:4] not in [b'<htm',b'<!DO']:p.write_bytes(r.content)
    except requests.RequestException as e: print(name,type(e).__name__,flush=True)
def jobs():
    gea="https://gea.esac.esa.int/tap-server/tap/sync"
    def tap(q):return dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)
    def viz(cat,rad=18):return {'-source':cat,'-c':f'{ra} {dec}','-c.rs':str(rad),'-out.all':'1','-out.add':'_r','-sort':'_r','-out.max':'150'}
    for tic,(sid,ra,dec) in targets.items():
        yield f'{tic}_galex.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',viz("II/335/galex_ais",180)
        yield f'{tic}_xp.fits','https://gea.esac.esa.int/data-server/data',dict(ID=str(sid),RELEASE='Gaia DR4',RETRIEVAL_TYPE='MEAN_SPECTRUM_XP',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='fits',VALID_DATA='false')
    for table in ['gaia_source','ap_xp','ap_rvs','ap_chem','ap_emission','all_source_rvs','all_source_flags','ap_xp_supp','vari_rotation_modulation','ap_class']:
        yield table+'.csv',gea,tap("SELECT * FROM gaiadr4."+table+" WHERE source_id IN (5583084926455785728,668547707285277440)")
    for tic,(sid,ra,dec) in targets.items():
        for name,cat in [('lamost','V/162'),('apogee','III/286'),('uvot','II/339'),('xmm','II/370'),('mass','II/246/out'),('wise','II/328/allwise'),('apass','II/336/apass9'),('tic','IV/39/tic82'),('skymapper','II/379/smssdr4')]:
            yield f'{tic}_{name}.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',viz(cat)
        yield f'{tic}_sdss.csv','https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch',dict(cmd=f'SELECT TOP 5 * from SpecObjAll s join dbo.fGetNearbySpecObjEq({ra},{dec},0.2) n on s.specobjid=n.specobjid',format='csv')
        yield f'{tic}_field.csv',gea,tap(f"SELECT * FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.0042))")
    for mass in ['0.30','0.40','0.50','0.60','0.70','0.80','0.90','0.95','1.00','1.05','1.10','1.15','1.20','1.25','1.30','1.334']:
        name='Table_Mass_'+mass
        yield name,'https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/'+name,{}
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(6) as pool:list(pool.map(get,jobs()))
