"""Compare observed transit chord drift with a secular maximum for any orientation."""
from physics import *
def main():
    rows=[]
    for r in read(HERE/'precession_data.csv'):
        h=r['host'];u=by(HERE/'host_limits.csv')[h];M,R,m,P=[float(u[k])for k in ('Msun','Rsun','mass_inner_mj','Pinner_day')]
        a=((P/365.25)**2*M)**(1/3)
        ar=a/(R*RSUN); J=float(r['J2'])
        gJ=1.5*J/ar**2/P
        assert float(u['ecc_inner'])<=.02
        for mo,po,e in [(10.,2**.5,.70),(5.,3.,.3),(13.,2**-.5,.7)]:
            g=core([M,R,m,P],mo,po*365.25,e)[0]
            # The orbital pole moves at speed 2pi*g * abs(cos I sin I).
            bmax=ar*np.pi*365.25*g
            db=abs(float(r['dbdt_yr']));low=db-2*float(r['err_plus'])
            # At fixed J2, outer orbit, M and R the ratio g/gJ scales as a^5.
            transition=a*(gJ/g)**.2
            b=((M+mo*JUP)*po**2)**(1/3)*np.sqrt(1-e*e)
            assert np.isclose(transition,(2*J*M/(mo*JUP)*(R*RSUN)**2*b**3)**.2)
            q2=b*np.sqrt((1-e)/(1+e))
            shape=dict(host=h,outer_mass_mj=mo,outer_year=po,eccentricity=e,
                       a_Rstar=ar,observed_abs_dbdt_yr=db,outer_max_abs_dbdt_yr=bmax,
                       ratio_obs_to_max=db/bmax,ratio_minus2err_to_max=low/bmax,
                       J2=J,J2_type=r['J2_type'],outer_to_J2_coeff=g/gJ,a_inner_au=a,
                       equal_coeff_radius_au=transition,equal_coeff_over_current=transition/a,pericenter_over_equal=q2/transition,
                       source=r['source'],reference=r['reference'])
            rows.append(shape)
            print(h,mo,round(bmax,7),round(db/bmax,2),round(low/bmax,2),round(g/gJ,6))
            # Independent ratio expression in periods only. Includes the outer mass.
            alt=ar*(.75*np.pi)*(mo*JUP/(M+mo*JUP))*P/365.25/po**2/(1-e*e)**1.5
            assert np.isclose(bmax,alt,rtol=1.e-10,atol=1.e-14)
    save('transit_drift.csv',rows)
if __name__=='__main__':main()
