from fetch import get, concurrent
def jobs():
 for obsid in ['92610126','881908028']:
    yield f'lamost_{obsid}.fits.gz','https://www.lamost.org/dr11/v2.0/spectrum/fits/'+obsid,{}
 for name in ['GALEX/GALEX.FUV','GALEX/GALEX.NUV','2MASS/2MASS.J','2MASS/2MASS.H','2MASS/2MASS.Ks','WISE/WISE.W1','WISE/WISE.W2','TESS/TESS.Red']:
    yield name.split('/')[1]+'.xml','https://svo2.cab.inta-csic.es/theory/fps/fps.php',dict(ID=name)
 for met in ['ckp00','ckm05','ckp02']:
    for t in range(4000,6500,250):
        name=f'{met}_{t}.fits'
        yield name,'https://ssb.stsci.edu/trds/grid/ck04models/'+met+'/'+name,{}
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(6) as pool:list(pool.map(get,jobs()))
