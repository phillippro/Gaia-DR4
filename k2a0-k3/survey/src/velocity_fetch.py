"""Reproduce the successful AIP query and Parquet export in one allocation."""
from delivery import job,AIP
from pathlib import Path
import csv,os,shutil
ids=[r['source_id'] for r in csv.DictReader(open('input/K2A0_1102.csv'))][int(os.environ['SIDE'])::2]
cols='source_id,transit_id,obs_time_rv,radial_velocity,radial_velocity_error,rv_validity_flag,rv_assumed_sb2'
q='SELECT '+cols+' FROM gaiadr4.rvs_epoch_parameters_single WHERE source_id IN ('+','.join(ids)+')'
job(AIP+'tap/async',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=300000),Path('raw/vel.tap'))
import rvexport
shutil.copyfile('raw/verified.csv','raw/vel.csv')
