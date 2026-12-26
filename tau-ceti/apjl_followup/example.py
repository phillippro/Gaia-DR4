"""Reproduce tau Ceti's 385.2 day projection and withheld predictions with NumPy.

Run directly from the project or the portable example folder. No network, Gaia
archive client, or ExoFit installation is required. The calibrated prediction
uses the original frozen 58-star model from the bright-star study.
"""
from pathlib import Path
import csv,sys
import numpy as np
ROOT=Path(__file__).resolve().parent
if not (ROOT/'correct.py').is_file():
    sys.path.insert(0,str(ROOT.parent/'independent_validation'))
import correct
import orbit_check as orbit
COLUMNS=['east','north','mu_e','mu_n','pf']
SID='2452378776434477184'

def table(key):
    with (ROOT/'out'/(key+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def array(data,columns):
    return np.array([[float(r[k]) for k in columns] for r in data])

def forecast(A,y,test):
    beta,_,rank,_=np.linalg.lstsq(A[~test],y[~test],rcond=None)
    assert rank==A.shape[1]
    return y[test]-A[test]@beta

def calculate():
    visits=table('tau_visits')
    ccd=table('tau_ccd')
    assert len(visits)==59 and len(ccd)==522
    assert {r['source_id'] for r in visits+ccd}=={SID}
    ids=[r['transit_id'] for r in visits]
    iv=np.array([ids.index(r['transit_id']) for r in ccd])
    g=np.array([int(r['group']) for r in visits])
    assert len(np.unique(g))==30
    X=array(visits,COLUMNS)
    Xccd=array(ccd,COLUMNS)
    y,sigma=array(ccd,['al_mas','sigma_mas']).T
    t=array(visits,['year_offset']).ravel()
    r,=[o for o in table('orbits') if o['label']=='Tau Ceti']
    args=orbit.rowargs(r)
    assert r['source_id']==SID and args[0]==385.2 and not args[1]
    z=orbit.measure(t,X,*args)
    fixed=orbit.prediction(t,X,*args)
    phi=2*np.pi*t*365.25/args[0]
    free=np.column_stack([v*X[:,j] for v in [np.cos(phi),np.sin(phi)] for j in (0,1)])
    # Repeat the first CCD fit using only training visits for every deletion.
    def reduce(keep):
        coef,_,rank,_=np.linalg.lstsq(Xccd[keep],y[keep],rcond=None)
        assert rank==5
        err=y-Xccd@coef
        visits=[]
        for j in range(len(ids)):
            same=iv==j
            w=1./sigma[same]**2
            visits.append([np.median(err[same]),np.average(err[same],weights=w)])
        return np.array(visits)*1000.
    np.testing.assert_allclose(reduce(iv>=0),array(visits,['median','weighted']),atol=.0001,rtol=1.e-7)
    model=correct.read_model(correct.MODEL)
    assert SID not in model['training_source_ids']
    correction=np.array([[float(correct.correct(row,model,m)['bias_uas']) for m in ['median','weighted']] for row in visits])
    cv=np.zeros((len(visits),2,2,3))
    for group in np.unique(g):
        test=g==group
        Y=reduce(~test[iv])
        for j,v in enumerate([Y,Y-correction]):
            cv[test,:,j,0]=forecast(X,v,test)
            cv[test,:,j,1]=forecast(X,v-fixed[:,None],test)
            cv[test,:,j,2]=forecast(np.c_[X,free],v,test)
    return z,cv,visits,correction

def main():
    z,cv,visits,bias=calculate()
    print('Tau Ceti | 522 CCDs, 59 visits, 30 time groups | 385.2 days')
    print('Signed alignment %+.6f | lost to parallax %.3f%% | lost next to a free offset %.3f%%'%
          (z['C'],100*z['parallax_loss'],100*z['C']**2))
    print('A free circle absorbs %.3f%% of a synthetic constant after five terms.'%(100*z['circular_offset_power_at_period']))
    print('Held-out rms (microarcseconds)')
    print('CCD method    Calibration     5 terms    + fixed    + free')
    calculated=np.sqrt(np.mean(cv**2,axis=0))
    for j,method in enumerate(['median','weighted']):
        for k,label in enumerate(['none','external']):
            print('%-13s %-12s %10.3f %10.3f %10.3f'%(method,label,*calculated[j,k]))
    # Published rounded values are a test of this independent reconstruction.
    np.testing.assert_allclose(calculated,[[[387.689,335.918,371.444],[335.124,409.062,340.872]],
                                          [[436.906,412.915,435.493],[385.259,477.887,453.611]]],atol=.002,rtol=0)
    print('Smaller is better. Fixed uses the reported track. Free adds four fitted sky coefficients.')
if __name__=='__main__':main()
