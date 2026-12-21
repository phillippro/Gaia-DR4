import pandas as pd,numpy as np
base=Path('../batch')
a=pd.read_csv(base/'outcomes.csv')
b=pd.read_csv(base/'tests.csv').set_index('endpoint')
v=b.loc['hit']
hits=a[a.hit]
def counts(s):
 return [int(s.without),int(s.withB)]
no,yes=counts(v)
def pp(x):return f'{x:+.2f}' if abs(x)>.0001 else '0.00'
def prob(x):return f'{x:.4f}'.rstrip('0').rstrip('.')
def intv(g):return f'[{pp(g.lo)}, {pp(g.hi)}]' if np.isfinite(g.lo) else 'Uninformative'
def row(s):
 return '|'.join(map(str,[s[0],*counts(s[1]),pp(s[1].delta),intv(s[1]),prob(s[1].p)]))
def test_table(cols):return T('Endpoint|No B|With B|Δ (pp)|95% interval (pp)|P\n'+'\n'.join(row((name,b.loc[key])) for key,name in cols))
summary=f'By 1 Myr, {yes}/96 trajectories with B and {no}/96 without B first met the hot-Jupiter criterion. Both rates were 3.125%, a difference of {pp(v.delta)} percentage points (paired P = {prob(v.p)}).'
pages[0]=pages[0].replace('The wide star B drove the intermediate companion c closer to the host in a subset of paired simulations. Whether that perturbation makes a surviving hot Jupiter more likely remains unresolved.',summary+' The simulations do not establish a migration advantage for B.').replace('What the pilot established','Earlier pilot results').replace('The next campaign must distinguish them and test whether the surviving planets reproduce the observed spin–orbit geometry.','The new campaign measures first attainment. Long-term survival and agreement with the observed spin–orbit geometry remain open.').replace('11–12</td><td>Rebuild the figures, run a small test, and plan the first six weeks.','11–12</td><td>Rebuild the pilot and plan the follow-up.</td></tr><tr><td>13–16</td><td>Review the new 192 trajectories, paired tests and numerical checks.').replace('This internal report uses the archived joint posterior and pilot integrations. All estimates are conditional on those inputs. The observing and simulation plans are recommendations for follow-up.','All estimates depend on the archived joint posterior, assumed wide orbit and tidal model.')
l=pages[0].index('<aside>');r=pages[0].index('</aside>');pages[0]=pages[0][:l]+'<aside><b>New experiment · pages 13–16.</b> The pericentre of c fell below 10 au in 24 of 56 eligible runs with B and none without B. Six systems account for all 24 crossings. This is evidence for the first step of the proposed cascade.'+pages[0][r:]
pages[9]=pages[9].replace('Start with 24 independent systems, four phase replicates per system and two paired branches. These 192 trajectories test the workflow and computational cost. A later precision target should determine the final sample size.','Pages 13–16 report the first 192 trajectories from this design. We used 24 systems, four phase replicates and two branches at the first horizon of 1 Myr. Further checks and parameter variations remain open.')
page('New experiment  /  01','How we ran the 192 trajectories','We sampled 24 distinct posterior rows once and varied the orbital phases four times per system. Removing B from each realization gives a matched control with identical inner Jacobi elements.',
h('Sampling and physical assumptions'),
p('We used rows 50–73 of <code>cascade/draws.csv</code>, outside both pilot sets. The parent draw used the NRM weights on page 2. Each system contributes equally. Seed 1921219 sets new mean anomalies for b, c and B. The nodes and apsidal directions stay fixed within each system. The median mass of c was 318 Jupiter masses and its initial pericentre ranged from 2.13 to 28.25 au.'),
p('The setup follows page 3, including a circular 3 au planet, 10° initial b–c tilt and a 0.15 solar-mass B at 730 au with eccentricity 0.7. The estimated B-to-c forcing time spans 0.66–3.32 Myr with a median of 1.43 Myr. The 1 Myr horizon samples early outcomes.'),
T("""Numerical route|No B|With B|Rule
Direct IAS15|36|36|Start at zero when the initial pericentre of c is below 8 au.
WHFast then IAS15|4|19|Replay to the last accepted 100 yr checkpoint and copy the Cartesian state.
WHFast throughout|56|41|No trigger through 1 Myr. Retain these runs in the denominator."""),
h('Switching and termination'),
p('The Newtonian WHFast step was 0.125 yr. Switch when e<sub>b</sub> exceeds 0.65, a<sub>b</sub> differs from 3 au by more than 0.8 au, q<sub>c</sub> drops below 6.5 au or absolute fractional energy drift exceeds 10⁻⁴. These settings supersede the pilot settings on page 8 for this batch.'),
p('IAS15 used ε = 10⁻⁸, GR and spin-coupled constant-lag tides from page 8. Spins start along the original orbit normal at handover. We checked elements every 20 yr, allowing one adaptive step of overshoot. A close encounter stops integration at the integrator step.'),
box('The event is the first sampled bound orbit with a<sub>b</sub> &lt; 0.10 au and e<sub>b</sub> &lt; 0.10 before a competing exit. A crossing ends the run. This design cannot measure how many hot Jupiters survive at 1 Myr.'))
page('New experiment  /  02','Did B increase migration?',summary,
plot('../batch/fates','Figure 6. Each column shows four phases (0–3), first without B and then with B. Matching rows within the two blocks share initial phases. Each cell records one outcome.'),
test_table([('hit','First hot Jupiter'),('tight','a below 0.1 au'),('exit','Other early stop')]),
p(f'In {int(v.only1)} pairs only the run with B qualified. In {int(v.only0)} only the control qualified. The system-level contrast was positive for {int(v.positive)} systems, negative for {int(v.negative)} and zero for {24-int(v.positive+v.negative)}. Omitting one system at a time gave {pp(v.loo_min)} to {pp(v.loo_max)} percentage points.'),
h('Inference across systems'),
p('Average the four paired indicators per system. Resample 24 whole systems with replacement 50,000 times for the percentile interval. For the two-sided test, flip each system’s contrast as a unit and sum the exact null probability of an absolute total at least as large as observed. This assumes symmetric signs under the null. With few informative systems the bootstrap interval and discrete test need not agree for other early stops.'),
box('All three events with B began with q<sub>c</sub> above 10 au (systems 53 and 54). All three controls began below it (71 and 72). B changed which systems migrated. These small subgroups leave the size and direction of the overall effect uncertain.'))
half=pd.read_csv(base/'half/matched.csv').set_index('endpoint')
x=half.loc['cross10'];y=half.loc['excite40']
u=pd.read_csv(base/'main/windows.csv');z=u[(u.qc>10)&(u.cross10==1)&u.first40.notna()]
dt=(z.first40-z.first10)/1000
page('New experiment  /  03','B drives c closer in six systems','Among 14 systems starting with q<sub>c</sub> above 10 au, all four phases of systems 53, 54, 58, 62, 64 and 65 crossed that threshold with B. No matched control crossed.',
plot('../batch/early','Figure 7. Each dot is the mean of four minimum pericentres. Bars span the four phases. The two branches of each pair share the shorter accepted WHFast interval.'),
test_table([('cross10','q of c below 10 au'),('excite40','e of b above 0.4')]),
p('The first row uses 56 pairs. The second includes all 60 pairs that started with q<sub>c</sub> ≥ 8 au. Shared windows span 38,700 yr to 1 Myr. We excluded the triggering output in both branches. Window length depends on dynamics, so the rates describe the screened interval only.'),
h('Time ordering and step sensitivity'),
p(f'Of 24 inward crossings, {len(dt)} also showed e<sub>b</sub> above 0.4 before the common window closed. The first recorded excitation followed the crossing by {dt.min():.1f}–{dt.max():.1f} kyr (median {dt.median():.1f} kyr). The ordering is consistent with the proposed cascade. It cannot distinguish secular excitation from scattering.'),
p(f'With a 0.0625 yr step and newly evaluated switch times, the pericentre counts were {int(x.withB)} with B and {int(x.without)} without B (P = {prob(x.p)}). For excitation the counts were {int(y.withB)} and {int(y.without)} (P = {prob(y.p)}). Crossing labels agreed in 112 of 112 runs and excitation labels in 117 of 120.'),
box('These secondary tests are exploratory. The nominal P = 0.03125 for inward crossings comes from six nonzero system contrasts. It is unadjusted for multiple tests and does not measure migration.'))
refs=pd.concat([pd.read_csv(base/f/'tidal.csv') for f in ['ref','ref2','ref3']]).set_index('j')
fixed=pd.read_csv(base/'fixed.csv')
def chk(j):
 if j not in refs.index:return 'Direct in main run' if a[a.j==j].trigger.iloc[0]=='direct' else 'No repeat'
 r=refs.loc[j]
 return {'lost':'Unbound exit','wide':'Wide exit','disruption':'Disruption','HJ':'Hot Jupiter','encounter':'Encounter','bound':'Bound'}[r.status]+f' at {r.t/1000:.1f} kyr'
tab='Run|ID / phase|B|Time (kyr)|a (au)|e|ψ|From zero with IAS15'
for r in hits.itertuples():
 tab+=f'\n{r.j}|{r.id} / {r.phase}|{"Yes" if r.B else "No"}|{r.t/1000:.1f}|{r.aend:.4f}|{r.eend:.3f}|{r.psi:.1f}°|{chk(r.j)}'
def split_counts(key):
 return '/'.join(map(str,counts(b.loc[key+'_flag'])))
page('New experiment  /  04','Which outcomes reproduce?',f'We repeated five selected shrinking orbits with IAS15 and REBOUNDx from time zero. {int((refs.status=="HJ").sum())} of the five reached the hot-Jupiter threshold in the repeats. These selected checks cannot estimate a corrected migration rate.',
T(tab),
p('The table lists all first attainments in the main run. All six were prograde at that time (stellar obliquity ψ below 90°). The last column refers to the same phases. The repeat changes the early force model and spin evolution as well as the integration method.'),
h('Competing events'),
p(f'Counts below are without B / with B. The planet crossed the stellar disruption boundary in {split_counts("disruption")} runs, including potential impacts. Another {split_counts("encounter")} approached c within the same distance cutoff. At 100 au, {split_counts("lost")} had unbound orbits relative to A and {split_counts("wide")} were still bound. A wide exit could return. The event rates apply only up to the first stop.'),
h('Numerical sensitivity'),
p(f'We also compared all 23 switched states at their original handover epochs with the WHFast step halved. In {int((fixed.drift_half>1e-4).sum())} runs, forcing the old epoch violated the 10⁻⁴ energy tolerance. We discard these as physical states. Among the rest the median absolute change in e<sub>b</sub> was {fixed.loc[fixed.drift_half<=1e-4,"de"].median():.3f}. The screen on page 15 recomputes switch times independently.'),
h('What to run next'),
p('Use direct integrations in both branches of whole systems selected before observing their outcomes. Log encounter geometry, spin and angular momentum through capture. Verify a secular continuation against a direct overlap before extending to 10, 50 and 400 Myr. Repeat with a broader tidal prior and a wide orbit conditioned on imaging.'),
box('Begin with <code>batch/README.txt</code>, <code>outcomes.csv</code> and <code>tests.csv</code>. This batch covers the fiducial model. It leaves the switch-epoch sweep, full restart tests and the astrophysical variations on page 10 for follow-up.'))
