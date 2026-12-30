"""Generate the research digest from final checkpoint ledgers."""
from summarize import *
z,f=collect()
orig='1310908754150989824'
acc='6423735473686817664'
q=z.loc[orig];l=z.loc[acc]
profile=pd.read_csv('output/period_profiles.csv',dtype={'source_id':str})
prof=profile[profile.source_id.eq(acc)]
assert len(prof)==38
def check(s):
 return int(s.fillna(False).sum())
def n(mask):return len(z[mask])
def val(x,d=1):return '—' if pd.isna(x) else f'{x:.{d}f}'
def tab(d):
 rows=['| Gaia DR4 source | P₃ (d) | e₃ | ΔBIC | Free | Joint | Main cautions |','|---|---:|---:|---:|---:|---:|---|']
 for sid,t in d.iterrows():
    issues=[]
    if t.period_limit:issues.append('period limit')
    if t.e_limit:issues.append('eccentricity limit')
    if t.boundary and not issues:issues.append('fit boundary')
    if t.annual:issues.append('annual')
    if t.nss_nearby:issues.append('other NSS period')
    if t.near_harmonic:issues.append('known harmonic')
    if not t.free_pass:issues.append('scan sensitive')
    if not t.family_pass:issues.append('noise test')
    if t.rv_status=='review':issues.append('RV fit')
    if t.rv_status=='too_few' or t.rv_status=='no_epochs':issues.append('limited RVs')
    if t.dyn_status=='tested' and t.survived==0:issues.append('0/4 survived')
    rows.append(f"| {sid} | {t.bestP:.3f} | {t.e3:.2f} | {t.bic:.1f} | {t.free_bic:.1f} | {val(t.joint_bic) if t.rv_status=='fit' else '—'} | "+', '.join(issues or ['review'])+' |')
 return '\n'.join(rows)
k=z[z.flag];new=z[z.new_screen]
a=z.old_flag
old_good=(z.old_status=='ok')
rv=z.rv_status.eq('fit')
db=z.primary_rv_status.eq('fit')&z.secondary_rv_status.eq('fit')
dyn=z.dyn_status.eq('tested')
def trend(mode):
 d=prof[prof['mode']==mode]
 return d.loc[d.model.eq('degree2'),'bic'].iat[0],d.loc[d.model.eq('orbit'),'bic'].max()
b0,b1=trend('control');c0,c1=trend('free')
out=f"""# Third-orbit search across all 1,102 K2A0 systems

Gaia DR4 · 30 December 2026 · SJTU π and Siyuan-1

**No new companion is confirmed.** The eccentric search found **{len(k)}** converged signals with ΔBIC above 20. **{len(new)}** lie outside the 34-source shortlist from the archived circular search. These are changes in screening status for stars the earlier study examined.

[Open the interactive catalogue](output/explorer.html) · [Additional flags](output/additional_signals.csv) · [All strong signals](output/strong_signals.csv) · [All 1,102 sources](output/all_systems.csv) · [Methods and thresholds](METHODS.md)

**Follow-up.** [Archive matches for 48 targets](validation/ground/REPORT.md) and [six detailed tests](validation/ground/deep/REPORT.md) re-evaluate these signals. The prediction tests here start near a nominated period. Repeating period selection on the training observations increased the total held-out error for each of the six stars.

## What held up

Of the {len(k)} strong signals, {n(z.free_pass)} retained ΔBIC above 10 with free scan terms and a period within 5 percent. {n(z.flag & z.boundary)} had an active bound on at least one fitted parameter. {n(z.flag & z.pred_pass)} passed the conditional prediction check. {n(z.joint_pass)} passed the shared-timing test, which can still be driven by astrometry. {n(z.family_pass)} cleared the survey-wide sign-test threshold. None passed the noise, scan and prediction checks together with all fitted parameters away from their bounds.

The original 41-day target, **Gaia DR4 {orig}**, gave {q.bestP:.3f} days. Its ΔBIC fell from {q.bic:.1f} with the calibration prior to {q.free_bic:.1f} with free scan terms. The joint fit gave {q.joint_bic:.1f}. The [earlier dedicated study](../field-test/RESULTS.md) tested luminous 2+2 models and field-matched calibration. The survey fit serves a different purpose and cannot settle that system's architecture.

### Survey-wide sign-test flags

{tab(z[z.family_pass])}

**Gaia DR4 2907602738096182784** is the 23.944-day lead. Its position and identifier match [ν¹ Columbae, HD 37430, in SIMBAD](https://simbad.idia.ac.za/simbad/sim-id?Ident=%40817223&Name=%2A+nu.01+Col&submit=submit). The old circular peak was 12.103 days. The eccentric peak improved all five held-out groups after additional optimization. The summed weighted prediction error was 44.7 percent of the two-orbit error. The signal nevertheless fails several checks.

- Fresh projected sign trials gave survey-wide probability proxies of 0.0042 with the control prior and 0.0063 with free orders 4 and 6. Independent Gaussian trials gave 0.5801 and 1.0000. The more flexible scan model reduced ΔBIC to 0.91. These results are sensitive to assumptions about measurement noise. [Additional simulations and prediction trials](output/targettest.json)
- The AL plus RV fit gave ΔBIC 7.51. The 66 measured velocities added −0.17 to the fit gain before the parameter penalty. The fitted sky ellipse, interpreted as the orbit of the measured star around a dark companion, predicts a semi-amplitude of 12.84 km/s. Fitting that waveform's amplitude to the velocities gave 0.48 km/s. The predicted signals for the two node choices raised RV RMS from 1.86 to 4.92 or 5.32 km/s. This disfavors the simple dark-companion interpretation. [Velocity check](output/rv_consistency.json)
- A repeat local fit ran into the adopted eccentricity ceiling. All four conditional 3+1 integrations stopped early. A luminous subsystem would require a different model. Treat this as an unresolved astrometric signal.

**Gaia DR4 2053347177588115584** gave 67.052 days, very close to the 66.789-day catalogue orbit. The frequency difference corresponds to only 0.11 cycles over the observed span. The enormous fitted 32 mas semimajor axis is incompatible with the adopted stellar hierarchy. Only one of five withheld groups improved, and total held-out error increased by 57 percent. Its trial-corrected estimate of 0.042 has a Monte Carlo upper bound of 0.077. Treat it as a degenerate fit to the known period.

For **Gaia DR4 {acc}**, the grid produced one exceedance in {int(l.deep_n):,} extended sign trials. The search-wide probability proxy is {l.family_proxy:.4f}, conditional on the projected noise model. The orbit reached {l.bestP:.0f} days and e = {l.e3:.2f}, both search limits. Extending the period range moved a local optimum to {l.extP:,.0f} days, beyond the {l.span:,.0f}-day baseline. The [broader profile](output/period_profiles.csv) is flat across much of the long-period range. With the control prior, quadratic acceleration gained {b0:.1f} BIC points versus {b1:.1f} for the best profiled orbit. With free scan terms these gains were {c0:.1f} and {c1:.1f}. **Treat this as an acceleration candidate with an unresolved period.** The separate NSS SB2 solution is near 14.986 days. Its paired velocities do not provide an independent long-period measurement.

## Which targets changed

{n(z.flag & a)} of the original 34 remained above threshold. {n(a & ~z.flag)} dropped below it. The {len(new)} additions include {n(z.new_screen & ~old_good)} previously unfinished solutions and {n(z.new_screen & old_good & ~z.old_P.between(10,1500))} previously out-of-band case. See the [comparison table](output/comparison.csv). The table below includes every additional flag. Free and joint columns are ΔBIC under the alternative scan model and the AL plus single-line RV model respectively.

{tab(new)}

## Coverage and limitations

| Measurement or test | Result |
|---|---:|
| Unique targets on π and Siyuan-1 | 551 + 551 |
| Astrometric visit counts matching the archive | 1,102 / 1,102 |
| Astrometric visits | {z.n.sum():,} |
| Converged before additional retries | {(z.pass1_k2 & z.pass1_k3).sum():,} |
| Converged after retries | {z.fit_ok.sum():,} |
| Of 55 archived problem cases, now converged | {n(~old_good & z.fit_ok)} |
| Raw and selected single-line RV epochs | {z.nraw.sum():,} / {z.nrv.sum():,} |
| Shared-timing single-line fits converged | {n(rv)} |
| Insufficient or absent single-line coverage | {n(z.rv_status.isin(['too_few','no_epochs']))} |
| Single-line fits still under review | {n(z.rv_status.eq('review'))} |
| Double-line measurements and usable pairs | {int(z.sb2_raw.sum()):,} / {int(z.sb2_n.sum()):,} |
| Systems with both double-line fits converged | {n(db)} |
| Systems integrated under four node choices | {n(dyn)} |
| Systems outside the adopted physical model | {n(~dyn)} |
| Systems with at least one survivor and ≥5 outer cycles | {n(z.dyn_pass)} |
| Source-specific injection trials | {int(z.ninj.sum()*3):,} |

The mean period recovery at 1×, 2× and 4× residual RMS was **{z.rec1.mean():.1%}, {z.rec2.mean():.1%} and {z.rec4.mean():.1%}**. Missed companions are plausible even at the largest injected amplitude. These are projected-search recovery fractions for the chosen injection distribution.

The short integrations assume a one-solar-mass primary, three dark companions and nested orbits. A luminous 2+2 system can fail this test even when physically stable. Full physical posteriors, independent observations and a literature-wide novelty check are outside this screening result. The [extra NSS solutions](output/NssTwoBodyOrbit.csv) are useful for checking period overlaps. Import source IDs as text to preserve all digits.

[Reproduction and provenance](README.md) · [Held-out predictions](output/validation_folds.csv) · [Slurm receipts for π](logs/hpc_slurm.psv) · [Slurm receipts for Siyuan](logs/sy_slurm.psv)
"""
assert n(z.review)==0 and z.fit_ok.sum()==1102 and set(z.index[z.family_pass])=={acc,'2907602738096182784','2053347177588115584'}
Path('RESULTS.md').write_text(out)
print('Report written with',len(k),'flags and',len(new),'additions')
