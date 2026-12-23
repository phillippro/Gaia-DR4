"""Recover the asteroseismic counterpart and historical SB1 flag. Do not duplicate underlying measurements."""
from archive_checks import get,stars,write
sid,ra,dec=stars['12']
raw=get('v12.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-c':f'{ra:.7f} {dec:+.7f}','-c.rs':4,'-out.max':500,'-out.add':'_r','-out.all':1})
def extract(key,fields):
    data=raw.split('#Name: '+key+'\n')[1].split('#Name:')[0].splitlines()
    cols=next(r for r in data if r.startswith('_r')).split('\t')
    rows=[dict(zip(cols,r.split('\t'))) for r in data if r[:1].isdigit()]
    assert len(rows)==1
    return {'table':key,**{k:rows[0][k].strip() for k in fields.split()}}
a=extract('J/AJ/167/208/table1','_r recno EPIC APOGEE GaiaEDR3 Teff logg-seis Mstar e_Mstar Rstar e_Rstar numax e_numax deltanu e_deltanu Age e_Age E_Age')
assert a['GaiaEDR3']==sid
b=extract('J/AJ/158/155/table6','_r recno Name Nobs plog Span Epoch1 Epoch2')
write('seismic.csv',[a]);write('sb1_flag.csv',[b])
sid,ra,dec=stars['17']
raw=get('v17.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-c':f'{ra:.7f} {dec:+.7f}','-c.rs':4,'-out.max':500,'-out.add':'_r','-out.all':1})
g=extract('J/A+A/711/A54/table1','_r recno GaiaDR3 Teff logg Lum e_Lum Rad e_Rad Mass e_Mass FlagParam FlagExt FlagLRM')
h=extract('V/160/shboost','_r GaiaDR3 Mass q_Mass')
assert g['GaiaDR3']==h['GaiaDR3']==sid
write('gspspec.csv',[g]);write('shboost.csv',[h])
