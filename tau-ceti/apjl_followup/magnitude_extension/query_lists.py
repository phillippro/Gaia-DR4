"""Build additional ADQL for single-source parallaxes and the complete OA comparison."""
import json
from select_sample import DATA, RAW, tapurl, read, save, G_BINS, COLUMNS, ROOT

def extra():
    ids=sorted(read(DATA/'sample.tsv').source_id)
    ids_b=sorted(read(ROOT.parent/'out/oa_elements.tsv').source_id)
    q={}
    for k in ('main','supp'):
        suf='_supp' if k=='supp' else ''
        q[f'directions_{k}.csv']=('SELECT source_id,ra,dec,period,eccentricity,t_periastron,'
             'a_thiele_innes,b_thiele_innes,f_thiele_innes,g_thiele_innes,parallax,parallax_error,'
             'astrometric_n_good_obs_al FROM gaiadr4.nss_two_body_orbit'+suf+
             " WHERE solution_type='OrbitalAlternative' AND period>=210 AND period<510")
    for i,group in enumerate([ids_b]+[ids[j:j+180] for j in range(0,len(ids),180)]):
        q[f'single_{i}.csv']=('SELECT source_id,ra,dec,parallax,parallax_error,astrometric_params,'
                 'astrometric_n_good_obs_al,ruwe FROM gaiadr4.all_source_astrometry WHERE source_id IN ('+
                 ','.join(group)+')')
    roster=read(DATA/'field_roster.tsv')
    ids=sorted(roster[roster.use].source_id)
    for j in range(0,len(ids),180):
        q[f'field_single_{j//180}.csv']=('SELECT source_id,parallax,parallax_error,astrometric_params,'
             'astrometric_n_good_obs_al,ruwe FROM gaiadr4.all_source_astrometry WHERE source_id IN ('+
             ','.join(ids[j:j+180])+')')
    return q

def complete_parallaxes():
    q={}
    for run in ['main','supp']:
        suffix='_supp' if run=='supp' else ''
        q[f'all_{run}.csv']=('SELECT a.source_id,a.ra,a.dec,a.parallax,a.parallax_error,'
          'a.astrometric_params,a.astrometric_n_good_obs_al,a.ruwe FROM gaiadr4.nss_two_body_orbit'+
          suffix+' AS o JOIN gaiadr4.all_source_astrometry AS a ON a.source_id=o.source_id'
          " WHERE o.solution_type='OrbitalAlternative' AND o.period>=210 AND o.period<510")
    return q

if __name__=='__main__':
    (DATA/'join_queries.json').write_text(json.dumps(complete_parallaxes(),indent=2)+'\n')
    qs=extra()
    (DATA/'extra_queries.json').write_text(json.dumps(qs,indent=2)+'\n')
    (RAW/'extras.json').write_text(json.dumps({n:tapurl(q) for n,q in qs.items()},indent=2)+'\n')
