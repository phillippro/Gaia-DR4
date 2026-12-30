"""Forecasts from the joint spectral and contemporaneous astrometric tests."""
from observations import example,risk,modes,shortdate
from evidence import load,one,get,f
from extension_print import L,U,R,ink,ocean,teal,mid,line,snow,amber,pct

def spectral(s):
    y=s.page('28   /   Planning with variable spectra','Seven visits for CD−35 2722',
       'The first priority is to find out whether the velocity change on B comes with a displacement on the sky. Reserve dates that keep a useful test if the weather costs one night.')
    y=s.section(y+17,'The proposed Paranal windows in 2027')
    ids=one('cd_sum_summary',program='protected7',case='target',truth='drawn',error=30)['v'].split()
    for j,i in enumerate(ids):
        r=one('cd_design_dates',i=i)
        x=L+j*U/7
        s.rect(x,y,U/7-3,47,teal if i=='7' else snow)
        s.txt(x+U/14-1,y+18,shortdate(i),10.5,'Strong',ocean if i=='7' else ink,'center')
        s.txt(x+U/14-1,y+35,r['utc'][11:16],9.2,'Body',mid,'center')
    y=s.note(y+53,'Dates and approximate midpoints in UTC. The sites, reference sources and instruments need a feasibility check. The September visit is especially valuable for the independent test on page 29.')
    y=s.para(y+12,'Two different criteria select the same seven visits from 1,716 options on the February–December menu. One uses spectra with relative positions. The other adds a separate absolute position of A to the relative measurement. Each optimizes the weakest result after one omission.')
    y=s.section(y+16,'Resolved spectra of B with relative astrometry')
    y=s.para(y,'Allow the line width and asymmetry to affect the measured velocity. The target family has a 150–200 day period and a mass fraction of at least 1.5%. The broader family allows a wider range of orbits. The formal velocity uncertainty is 50 m/s per visit.')
    rows=[['Data per night','Target','One loss','Broad','Peak false alarm']]
    for label,r in risk():
        rows.append([label,pct(f(r,'target')),pct(f(r,'target_min')),pct(f(r,'coupled')),pct(f(r,'peak_false'),2)])
    y=s.table(y+11,[201,65,72,60,111],rows,highlight=(4,))
    y=s.caption(y,'Simulated recovery with empirical line changes and clean data. One loss gives the lowest target recovery over the seven known omissions. The last column takes the highest control rate for a full schedule, including one possible hidden defect. Sky precisions refer to one relative coordinate.')
    y=s.section(y+16,'Calibration can dominate the result')
    y=s.para(y,'At 100 µas, a separate model allows the entire campaign to be noisier than quoted. On healthy data the target recovery is 33% without calibration stars, 44% with six independent controls and 50% with 24. With 24 controls, the highest false-alarm rate on the calibration grid is 1.03%.')
    y=s.call(y+14,'Record failed visits independently',
       'Two unrecognized 0.5 mas defects can drive false alarms to 10.7%. Use independent reference measurements, preserve the full covariance and keep line-shape diagnostics for every spectrum.')
    s.note(y+11,'Methods 110–111. Calculations use the same 22 historical nights and test on different numerical integrations. Page 10 describes an earlier design under a rigid spectrum. The results are conditional forecasts.')

def position(s):
    y=s.page('29   /   A direct test of the host','Cancel the motion of the star',
      'Add the absolute position of A to B minus A in a common tangent plane at one instant. This removes any stellar wobble. A displacement of B remains.')
    y=s.section(y+17,'Why do this with new data?')
    y=s.para(y,'Of the 164 relative positions on 20 systems, zero have a Gaia A visit within a day. The closest nominal gaps are 1.83 days for Gl 758, 9.87 for HD 206893 and 12.23 for CD−35 2722. Each Gaia scan measures one projection. Current fits use the actual times and scan directions.')
    y=s.section(y+15,'Move the same relative signal from B to A')
    y=s.para(y,'Use the seven CD−35 2722 dates and independent 30 µas errors in each channel per axis. The sum has 42.4 µas errors. Fit position, drift and acceleration per axis plus a common parallax. Test the residuals at 1%. For the copy on A require an equivalent mass of at most 13 Jupiter masses.')
    def prob(lag,method,truth):
        r=one('cd_sum_weights_summary',case='target',truth=truth,lag=float(lag),weighting='integrated',method=method)
        return pct(f(r,'s30'),2)
    rows=[['Timing of A','Target on B','Copy on A','Target, bracket','Copy, bracket']]
    for lag in [0,1,3,7,30]:
        label='Same time' if lag==0 else ('1 day' if lag==1 else str(lag)+' days')
        rows.append([label]+[prob(lag,b,t) if lag or b=='after' else '—' for b in ['after','bracket'] for t in ['drawn','planet_copy']])
    y=s.table(y+12,[108,90,84,115,112],rows,highlight=(1,4))
    y=s.caption(y,'Probability of flagging the summed track. The first two columns of rates use A at the indicated delay. The last two average A at equal intervals on either side, keeping the same effective error. Timing matters even if both channels are precise.')
    y=s.para(y+12,'With simultaneous measurements, the target recovery is 77.96% without another stellar planet and 77.98% with one. The broad satellite family gives 12.14%. The test can flag any change in B’s light distribution. Identifying an orbit needs further evidence.')
    y=s.section(y+16,'Which omission costs the most power?')
    rec=get('cd_sum_conditional',program='protected7',case='target',truth='drawn',error=30)
    assert len(rec)==8
    y+=5
    for j,r in enumerate(sorted(rec,key=lambda q:int(q['lost']))):
        a=f(r,'average');key=r['lost']
        x=L+j*(U/8);w=U/8-7;c=ocean if key=='-1' else amber if key=='7' else mid
        s.rect(x+2,y,w,68,snow)
        s.rect(x+2,y+68*(1-a),w,68*a,c)
        s.txt(x+2+w/2,y+61,pct(a),9,'Strong','#FFFFFF','center')
        s.txt(x+2+w/2,y+82,'All kept' if key=='-1' else shortdate(key),8.8,'Body',ink,'center')
    y=s.note(y+92,'Target power for each known loss, using resampled integrations. If the unreliable date is unknown, requiring every deletion to pass protects against one arbitrary defect but reduces clean recovery to 33%.')
    s.note(y+10,'Methods 112–114. The timing comparison integrates the stored orbit weights. The two forecasts on pages 28 and 29 use different measurements and share old data. Their success rates cannot be multiplied.')

def compare(s):
    y=s.page('30   /   Simulated recovery','Fourteen prospective host tests',
      'Gl 758 offers the strongest response to a 0.4 Jupiter mass satellite at 171.4 days. HD 206893 is the next most sensitive at this benchmark. Neither result implies a satellite is present.')
    y=s.para(y+15,'Assume 16 visits over three seasons. Measure A and B minus A simultaneously with independent 30 µas errors per axis. Test the residual motion at 1% after removing the wide orbit.')
    rows=[['System','Modes','Eligible','B, 0.4','Other fit','Copy A','B, 1','80% mass']]
    for r in example():
        cell=lambda k,n=1:pct(f(r,k),n) if r[k] else '—'
        rows.append([r['system'],modes(r),cell('eligible04'),cell('power04'),cell('alternate04'),cell('twinA04',2),cell('power1'),r['first80']or '—'])
    y=s.table(y+13,[90,44,64,60,64,60,60,67],rows,rh=18.5,hs=8,size=9.1,highlight=(1,2),emph=(3,))
    y=s.caption(y,'Eligible gives the fraction passing a mass and Hill screen at 0.4 Jupiter masses. Rates on B at 0.4 and 1 Jupiter mass are conditional on passing at that mass. Other fit repeats 0.4 with another solution. Copy A matches the same relative wobble with a stellar planet of at most 13 Jupiter masses.')
    y=s.note(y+7,'Last column in Jupiter masses. Require ≥80% power and ≥500 eligible cases per validation set, with at least half eligible overall. A dash marks an unavailable result. A Hill screen does not guarantee stability.')
    y=s.section(y+15,'Why removing the wide orbit matters')
    y=s.para(y,'With only a quadratic per axis and a shared parallax, 99.25% of HD 206893 controls would trigger. Use earlier orbits to remove the most uncertain patterns of sky motion until the full residual norm in training is at most 5 µas. The modes column counts the patterns removed. Every mean null rate in the held-out integrations fell below 1%.')
    y=s.call(y+14,'Use the comparison to plan a test',
       'Check attainable precision and frame stability first. Detecting excess motion leaves the orbital period unknown. A blind period search can select aliases.')
    s.note(y+11,'Methods 115–116. The offline report varies the period, cadence, mass, seasonal offsets and precision. These 14 systems are already in the survey.')

