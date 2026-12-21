from fieldtest import *
from taps import tap
def controls(i,ra,dec,t):
 name='field'+i
 get((name,tap("SELECT TOP 50 source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',"+str(ra)+","+str(dec)+",0.12)) AND phot_g_mean_mag BETWEEN 13 AND 17.5 ORDER BY phot_g_mean_mag")))
 test(name,'nearby'+i,ra,dec,t)
if __name__=='__main__':controls('1659',254.95157,44.018227,3499.421779039312)
