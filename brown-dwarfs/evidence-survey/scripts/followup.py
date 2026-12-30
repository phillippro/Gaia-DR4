"""Join reference Bayes factors, measured peak tests and forecast scenarios.
Each comparison retains its own data selection. No pooling of likelihoods.
"""
from host_summary import R,D,read,table,get
import sys
def build(write=False):
    overview={z['id']:z for z in read(R/'overview.csv')}
    scans={z['hd']:z for z in read(R/'host_peaks.csv')if z['model']=='same' and int(z['task'])<14}
    sim={(z['hd'],z['plan'],z['season']):z for z in read(R/'sum14_calendar_summary.csv')
          if (z['alternate'],z['period'],z['mass'])==('0','band','0.4')}
    windows=read(D/'inputs'/'sum_extended.csv')
    assert len(scans)==14
    out=[]
    for hd,s in scans.items():
        o=overview[hd]
        assert o['scientific_rank']=='1' and o['Gaia_B']=='0'
        z=sim[hd,'mix4','0']
        assert int(z['min_valid'])>=500
        v=[u for u in windows if u['hd']==hd and u['program']=='mix4']
        assert len(v)==16 and z['system']==o['system']
        q=dict(system=o['system'],hd=hd,companion=o['companion'],Gaia_A=o['Gaia_A'],
              **get(o,'A0 B0 AB_A period_days'),scan_reduction=s['case'],
              capped_peak_days=s['peak'],peak_mass_Mj=s['mass'],cap_Mj=s['cap'],
              peak_noise_tail=s['noise_p'],peak_stellar_tail=s['A_tail'],
              sim_eligible=z['eligible'],sim_min_eligible=z['min_valid'],
              original3_right=sim[hd,'three','0']['right'],revised3_right=sim[hd,'mix3','0']['right'],
              revised4_right=z['right'],revised4_peak=z['flag'],revised4_right_family=z['right14'],
              revised4_right_season_offsets=sim[hd,'mix4','1']['right'],
              revised4_earliest=v[0]['utc'],revised4_last=v[-1]['utc'],site=v[0]['site'],
              observed_source=o['source'],observed_note=o['note'])
        out.append(q)
    out.sort(key=lambda x:-float(x['revised4_right']))
    assert out[0]['hd']=='182488'
    table('followup',out,write)
    print('Forecasts joined to independent observed summaries',len(out),out[0]['system'])
if __name__=='__main__':build('--write'in sys.argv)
