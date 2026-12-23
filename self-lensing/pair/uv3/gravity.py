"""Surface gravity consistency test for a single hydrogen-atmosphere emitter.
Interpolate *surface* fluxes vs log g, T from the Montreal sequences. M fixed, R free.
For each pair of bands fit two parameters to two numbers. The remaining band is a prediction."""
import numpy as np, pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares
from optical import load,model,GM,RE
def build(ebv,d=138.16):
    temperatures=np.arange(7000,25001,25.)
    spectra=[]
    for mass in ['0.30','0.40','0.50','0.60','0.70','0.80','0.90','0.95','1.00','1.05','1.10','1.15','1.20','1.25','1.30','1.334']:
        data=load(mass,'H')
        data=data[np.isfinite(data[:,40:42]).all(axis=1)]
        optical,radius=model(mass,'H',d,ebv)
        g,fu,nu=PchipInterpolator(data[:,0],data[:,[1,40,41]],axis=0)(temperatures).T
        flux=3631e6*(10/d)**2*10**(-.4*(np.array([fu,nu])+ebv*np.array([8.06,7.95])[:,None]))
        spectra.append(np.vstack([g,np.log(np.vstack([flux,optical(temperatures)*1e6])/radius(temperatures)**2)]))
    grid=PchipInterpolator(temperatures,np.array(spectra),axis=-1)
    def surface(t,r,m):
        g=np.log10(GM*m*100/(RE*r)**2)
        values=grid(t)
        assert values[0,0]<=g<=values[-1,0]
        return np.exp([np.interp(g,values[:,0],v) for v in values[:,1:].T])*r**2
    return surface
def main():
    obs=pd.read_csv('63082902_galex_match.csv')
    obs=obs[(obs.sep_arcsec<2)&(obs.fuv_artifact==0)&(obs.nuv_artifact==0)&(obs.fuv_mag>0)]
    st=pd.read_csv('sed_summary.csv')
    b=st[(st.tic==63082902)&(st.metal=='ckp00')].iloc[0]
    rows=[]
    for ebv in [0.,.03,.054]:
        surface=build(ebv)
        for m in [1.02,1.08,1.14]:
            for row in obs.itertuples():
                for ppm in [3384,3613,3852]:
                    primary=b.TESS_Jy*1e6
                    target=np.array([row.fuv_flux-b.FUV_uJy,row.nuv_flux-b.NUV_uJy,primary*ppm/(1e6-ppm)])
                    for pair,idx in [('FUV+NUV',[0,1]),('FUV+TESS',[0,2]),('NUV+TESS',[1,2])]:
                        predict=lambda p:surface(*p,m)
                        opt=least_squares(lambda p:np.log(predict(p)/target)[idx],[11000.,1.25],bounds=([7000.,.57],[25000.,2.45]))
                        T,R=opt.x
                        F,N,te=predict(opt.x)
                        rows.append(dict(mass=m,ebv=ebv,mjd=row.mjd,ppm_data=ppm,pair=pair,T=T,R_earth=R,
                            logg=np.log10(GM*m*100/(RE*R)**2),FUV_uJy=F,NUV_uJy=N,tess_ppm=1e6*te/(te+primary),
                            FUV_missing_uJy=target[0]-F,NUV_missing_uJy=target[1]-N,
                            max_frac_misfit=np.max(abs(np.expm1(opt.fun)))))
    d=pd.DataFrame(rows)
    print(d[(d.ebv==.03)&(d.mass==1.08)&(d.ppm_data==3613)].to_string(index=False))
    print('worst fractional residual for two fitted bands',d.max_frac_misfit.max())
    d.to_csv('63082902_gravity.csv',index=False)
if __name__=='__main__':main()
