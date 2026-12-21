import csv,subprocess
r=list(csv.DictReader(open('stars.csv')))
ids=','.join(a['source_id'] for a in r)
subprocess.run(['python','q.py','SELECT source_id,non_single_star,sea_env_flag,phot_variable_flag,has_epoch_image FROM gaiadr4.all_source_flags WHERE source_id IN ('+ids+')','flags.csv'])
