"""Prospective, conditional power only. No observed states enter the evidence twice."""
import datetime as dt
from evidence import *

def shortdate(i):
    d=dt.date.fromisoformat(one('cd_design_dates',i=i)['date'])
    return f"{d.day} {d:%b}"

@lru_cache(None)
def example():
    r=sorted(get('sum14_modes_focus',period=171.4),key=lambda t:-f(t,'power04'))
    assert len(r)==14 and all(int(t['min_pair04'])>=500 and int(t['min_valid1'])>=500 for t in r)
    assert all(int(t['modes_min'])<=int(t['modes_max'])<25 and f(t,'matched04')==f(t,'eligible04') for t in r)
    return r

def modes(x):
    a,b=x['modes_min'],x['modes_max']
    return a if a==b else a+'–'+b

def risk():
    keys=[('none','veo','Spectra and line shape'),('100','sky','Relative only, 100 µas'),('100','v','Velocity and 100 µas'),
          ('100','veo','Shape, velocity and 100 µas'),('30','veo','Shape, velocity and 30 µas')]
    return [(label,one('cd_risk_summary',program='worst7',model=model,data=data,fit='offset',star='off',sigv=50)) for model,data,label in keys]

def compact(r,keys):
    return [None if r[k]=='' else round(f(r,k),7) for k in keys.split()]

def observing():
    titles=dict(protected7='7 · allow a loss',complete7='7 · assume all visits',protected6='6 · allow a loss',
            complete6='6 · assume all visits',spectral6='6 · optimize spectra with positions')
    dates={q['i']:shortdate(q['i']) for q in load('cd_design_dates')}
    plans={pr:dict(title=name,data={})for pr,name in titles.items()}
    for r in load('cd_sum_conditional'):
        if r['case'] not in ('target','coupled'):continue
        tag='copy' if r['truth']=='planet_copy' else r['case']
        p=plans[r['program']]
        ids=r['v'].split()
        assert p.setdefault('dates',ids)==ids
        key=r['error']+'_'+r['lost']
        rec=p['data'].setdefault(key,{})
        assert tag not in rec
        rec[tag]=compact(r,'average A noA calibrated average_lo average_hi degrees') if tag=='target' else f(r,'average')
    for p in plans.values():
        assert len(p['data'])==9*(len(p['dates'])+1)
        assert all(set(t)=={'copy','target','coupled'} for t in p['data'].values())
    grid={};systems={}
    for r in load('sum14_modes_summary'):
        k=r['hd']
        systems[k]=r['system']
        tag='annual' if r['season']=='1' else r['program']
        key='_'.join((k,tag,r['sA'],r['sR'],r['period']))
        assert key not in grid
        v=[int(r['modes_min']),int(r['modes_max']),r['first80'],f(r,'max_fp')]
        for label in ('04','1'):
            fields='eligible matched min_valid min_pair alpha copy_mass power power_min power_max noA planet twinA twinB alternate'
            v.append(compact(r,' '.join(h+label for h in fields.split())))
        grid[key]=v
    assert len(grid)==1764 and len(systems)==14
    return dict(plans=plans,dates=dates,grid=grid,systems=systems)

def report():
    table=[]
    for r in example():
        alt=f"{f(r,'alternate04'):.1%}" if r['alternate04'] else '—'
        table.append(f"| {r['system']} | {modes(r)} | {f(r,'eligible04'):.1%} | {f(r,'power04'):.1%} | {alt} | {f(r,'twinA04'):.2%} | {f(r,'power1'):.1%} | {r['first80'] or '—'} |")
    table='\n'.join(table)
    spec='\n'.join(f"| {label} | {f(r,'target'):.1%} | {f(r,'target_min'):.1%} | {f(r,'coupled'):.1%} | {f(r,'peak_false'):.2%} |" for label,r in risk())
    return f"""## 9. A direct experiment to separate A and B

For a new observing program I would prioritize **Gl 758** for a sensitive general test, **HD 206893** for a test of the specific host ambiguity, and **CD−35 2722** to determine whether the spectral variations accompany sky motion. The assumed astrometric precision needs independent verification on each pair.

### Measure A and B minus A at the same time

An absolute position of A plus a relative position of B minus A gives the absolute position of B in the same tangent plane. Any stellar wobble cancels in the sum. The relative series by itself can assign the same displacement to either body with opposite signs. Preserve the raw covariance, including cross terms, and avoid adding the sum as another observation of the same data. [Equations, assumptions and tests](HOST_SUM.md)

In the initial 20 imaging data sets, **none of the 164 relative measurements had a Gaia A visit within a day**. Only ten were within a week. The smallest nominal gaps are 1.83 days for Gl 758, 9.87 for HD 206893 and 12.23 for CD−35 2722. Gaia also measures one projected coordinate per scan. The existing fits evaluate the predicted orbit at the actual times of both instruments. [Epoch audit](results/image_epoch_summary.csv)

### Seven visits for CD−35 2722

Two separate criteria selected the same [Paranal windows in 2027](results/cd_sum_visits.csv) when protecting against a lost visit. They are **5 February, 5 March, 5 April, 5 September, 5 October, 20 November and 20 December**. Both searches compare 1,716 calendars on the February–December menu before testing on separate integrations of the previous data. The earlier January schedule tests a rigid spectral model. These new comparisons allow measured velocities to respond to line width and asymmetry.

The first experiment pairs resolved velocities of B with relative positions. The target family has a period of 150–200 days and mass fraction at least 1.5%. The broad family allows a wider prior. Formal velocity errors are 50 m/s, including covariance with shape where used. The table reports recovery with empirical changes in line shape and healthy data. A known loss is the worst single omitted visit for that row. The final column gives the largest validation false-alarm rate across the tested controls with all visits, including up to one unidentified bad night.

| Measurements | Target | With one known loss | Broad | Peak false alarm |
|---|---:|---:|---:|---:|
{spec}

Calibration matters. With 100 µas positions and an uncertain additional noise floor, a separate test recovers the target in 33%, 44% and 50% with zero, six and 24 independent controls. Even the last test can falsely flag 10.7% of cases when **two** dates have unrecognized 0.5 mas errors. [Spectral tests](results/cd_risk_summary.csv) · [Calibration study](results/cd_precision_summary.csv)

The second experiment uses only simultaneous astrometry. Assume independent 30 µas measurements per coordinate of A and B minus A, giving 42.4 µas for their sum. Remove a quadratic per coordinate and common parallax. At a single-test 1% threshold, integrating over the weighted orbit states gives **77.95%** power for the target and **12.14%** for the broader family. The target rate is 77.96% without a further stellar planet and 77.98% with one. Assign the same relative signal to a stellar planet of at most 13 Jupiter masses and 1.00% pass. Measuring A seven days late raises this to 6.76%. Symmetric observations seven days either side give 1.10% at the same effective precision.

A known loss of 5 September reduces target recovery to 48.9% in the resampled calculation. Requiring the signal to survive **every** single-visit deletion gives 33.2% even on clean data. This is the cost of protecting against an unknown corrupted date. The two observing experiments share data and use different nulls. Their success rates cannot be multiplied. [Timing and model weights](results/cd_sum_weights_summary.csv) · [Weather losses](results/cd_sum_conditional.csv) · [Unrecognized defects](results/cd_sum_unknown.csv)

### The same test on 14 imaging systems

Use 16 prospective visits over three seasons with independent 30 µas errors in each channel and coordinate. At this precision, wide-orbit uncertainty alone would make a simple quadratic trigger on **99.25% of simulated HD 206893 controls**. Learn the uncertain directions of the wide trajectory from older data, remove them, and calibrate the remaining statistic with a 5 µas bound on the training residual norm. All mean null rates per validation set were below 1% in the [model checks](results/sum14_modes_nulls.csv).

The 171.4-day injections below are a common benchmark across the 14 systems. “Pass” gives the fraction of the 0.4 Jupiter mass trials passing an approximate Hill and mass-ratio screen. Power on B is conditional on this screen, at each mass separately. The alternate solution uses another integration or reduction. The stellar copy has the same relative motion as the 0.4 Jupiter mass signal and requires an equivalent planet of at most 13 Jupiter masses on A. The last column gives the smallest tested mass in Jupiter masses reaching 80% power in every main validation set with at least half eligible and 500 eligible per set. A dash marks an unavailable comparison or unmet criterion.

| System | Directions removed | Pass | B at 0.4 | Alternate | Copy on A | B at 1 | First 80% |
|---|---:|---:|---:|---:|---:|---:|---:|
{table}

These are probabilities of flagging residual motion in simulated observations. A period or orbital origin still has to be demonstrated. Short-lived surface structure, blends or calibration errors can move the measured light. The threshold refers to a single prespecified test. [Plan and error choices](results/sum14_modes_summary.csv) · [All masses](results/sum14_modes_power.csv) · [Dates](inputs/sum_dates.csv) · [Methods, sections 110–116](METHODS.md)"""

