import csv,subprocess
r=list(csv.DictReader(open('stars.csv')))
q="SELECT source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<17 AND ("+' OR '.join("1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.7f,%.7f,0.00278))"%(float(a['ra']),float(a['dec'])) for a in r)+")"
subprocess.run(['python','q.py',q,'near.csv'])
