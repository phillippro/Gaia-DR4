from tap import fetch
fetch('m',"select g.source_id,g.ra,g.dec,g.pmra,g.pmdec,g.parallax,g.parallax_error,g.phot_g_mean_mag,g.bp_rp from gaiadr4.nss_multiple_orbits as m join gaiadr4.gaia_source as g on m.source_id=g.source_id",'mm')
fetch('m',"select source_id,solution_type,period_error,t_periastron,a_thiele_innes,b_thiele_innes,f_thiele_innes,g_thiele_innes,period2_error,t_periastron2,a_thiele_innes2,b_thiele_innes2,f_thiele_innes2,g_thiele_innes2 from gaiadr4.nss_multiple_orbits",'elements')
