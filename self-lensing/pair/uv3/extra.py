from fetch import get, concurrent,targets
def jobs():
    def tap(q):return dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)
    for tic,(sid,ra,dec) in targets.items():
        yield f'{tic}_rvs.fits','https://gea.esac.esa.int/data-server/data',dict(ID=str(sid),RELEASE='Gaia DR4',RETRIEVAL_TYPE='MEAN_SPECTRUM_RVS',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='fits',VALID_DATA='false')
        for tag,kind in [('rv','EPOCH_PARAMETERS_RVS_SINGLE'),('timespec','EPOCH_SPECTRUM_RVS')]:
            yield f'{tic}_{tag}.fits','https://gea.esac.esa.int/data-server/data',dict(ID=str(sid),RELEASE='Gaia DR4',RETRIEVAL_TYPE=kind,DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='fits',VALID_DATA='false')
    yield 'nss_masses.csv','https://gea.esac.esa.int/tap-server/tap/sync',tap("SELECT * FROM gaiadr4.nss_masses WHERE source_id IN (5583084926455785728,668547707285277440)")
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(5) as pool:list(pool.map(get,jobs()))
