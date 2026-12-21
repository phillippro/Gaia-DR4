from taps import *
import pandas as pd
d=pd.read_csv('wd',dtype=str)
def ids(i,j):return ','.join(d.DR3_source_id[i:j])
def dat(s):return data(s)+'&DATA_STRUCTURE=DATAMODEL_STANDARD&VERBOSE=true'
def nq(i,j):return tap('SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ('+ids(i,j)+')')
if __name__=='__main__':run(dict(d0=dat(ids(0,3)),n0=nq(0,180),n1=nq(180,360),schema=tap('SELECT TOP 2 * FROM gaiadr4.dr3_neighbourhood'),d1=dat(ids(0,1)).replace('CSV','VOTABLE')+'&VALID_DATA=false',d2=dat(ids(0,10)).replace('CSV','FITS')))
