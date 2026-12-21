from weasyprint import HTML
from pathlib import Path
from html import escape
pages=[]
def page(tag,title,lead,*body):
 n=len(pages)+1
 pages.append(f'<section><header>HAT-P-7 <em> / </em> {tag.upper()} <span>19 DEC 2026</span></header><h1>{title}</h1><div class="lead">{lead}</div>'+''.join(body)+f'<footer>POSTDOCTORAL RESEARCH GUIDE <em> / </em> ORBITAL DYNAMICS<span>{n:02}　/　16</span></footer></section>')
def T(data):
 out='<table>'
 for i,l in enumerate(data.strip().splitlines()):
  k='td' if i else 'th';out+='<tr>'+''.join(f'<{k}>{v}</{k}>' for v in l.split('|'))+'</tr>'
 return out+'</table>'
def h(s):return '<h2>'+s+'</h2>'
def p(s):return '<p>'+s+'</p>'
def box(s):return '<aside>'+s+'</aside>'
def plot(n,txt):return f'<img src="{n}.png"><small>{txt}</small>'
def eq(s):return '<div class="eq">'+s+'</div>'
def code(s):return '<pre>'+escape(s)+'</pre>'
def li(*args):return '<ul>'+''.join('<li>'+v+'</li>' for v in args)+'</ul>'
page('Executive summary','Testing the eccentricity cascade in HAT-P-7','The wide star B drove the intermediate companion c closer to the host in a subset of paired simulations. Whether that perturbation makes a surviving hot Jupiter more likely remains unresolved.',
h('What the pilot established'),
T('''Question|Evidence from the pilot|Interpretation
Does B change the orbit of c?|Among 18 initially wider pairs, c crossed inside 10 au in 8 runs with B and none without B.|A measurable effect under the adopted geometry.
Can the planet become eccentric at low mutual inclination?|In four selected direct integrations, the planet first exceeded e = 0.4 at mutual inclinations of 9.2°–13.1°.|Consistent with an early stage of the cascade.
Does this produce a hot Jupiter?|Four runs that switched integrators met the migration criterion. None repeated that outcome under direct integration from the start.|The migration efficiency has yet to converge.'''),
h('Why the distinction matters'),
p('A close passage can strip orbital energy through tides, scatter the planet onto a wide orbit, or destroy it. Measuring only the rise in eccentricity counts all three possibilities together. The next campaign must distinguish them and test whether the surviving planets reproduce the observed spin–orbit geometry.'),
box('<b>First task.</b> Reproduce the matched-window counts on page 4 and the four candidate checks on pages 6–7. Preserve the original output directories. A direct run with the same identifiers should reproduce the event definitions even when the chaotic trajectories diverge.'),
h('How to use this guide'),
T('''Pages|Research task
2–3|Identify observational constraints and assumptions about the primordial orbits.
4–7|Trace paired outcomes, time ordering, and the failed migration replications.
8–10|Audit numerical physics, define outcomes, and design a controlled campaign.
11–12|Rebuild the figures, run a small test, and plan the first six weeks.'''),
p('<b>Scope.</b> This internal report uses the archived joint posterior and pilot integrations. All estimates are conditional on those inputs. The observing and simulation plans are recommendations for follow-up.'))
page('Observational constraints','What the orbit fit tells us','The joint fit constrains the present system. Using its draws as possible initial conditions tests whether a pathway is dynamically accessible. Reconstructing the past requires an additional likelihood for the evolved system.',
p('The baseline analysis used 130 radial velocities (RVs), 677 transit times, 700 Gaia DR4 along-scan measurements from 80 visits, and eight Keck/NIRC2 K′ non-redundant aperture masking (NRM) exposures from 13 August 2014. Three experimental KPF nightly velocities were excluded. Brackets below give the 16th and 84th percentiles.'),
T('''Photocentre-corrected model|Mass of c (M<sub>Jup</sub>)|i<sub>c</sub> to line of sight|q<sub>c</sub> (au)
Without NRM|291 [162, 498]|93° [55°, 128°]|9.0 [4.9, 17.0]
With NRM|324 [281, 364]|63° [45°, 100°]|10.7 [5.6, 18.2]'''),
plot('post','Figure 1. The interference data narrow the mass distribution under the assumed luminosity model. The two periastron distributions overlap substantially. The dashed line marks the exploratory 10 au threshold.'),
h('Carry the uncertainty in the NRM signal forward'),
p('The Bayes factor for a coherent orbital signal relative to calibrated closure-phase noise was 20.65 under a Student-t model and 5.91 under Gaussian noise. Against a model with a randomized position-angle offset, the advantage was only about 2.8. The original weak peak is unconfirmed. Reweighting gave a nominal effective sample size of about 1,802.'),
p('The light fraction in Gaia G reduces the median stellar reflex amplitude by about 0.48%. For a relative orbit, the photocentre amplitude scales with the absolute difference between the secondary mass fraction and its G-band light fraction. The NRM solution also assumes a main-sequence mass–luminosity relation.'),
box('<b>Required sensitivity run.</b> Repeat the dynamics with and without NRM. In <code>weighted.csv.gz</code>, exclude the KPF group first. Normalize <code>weight</code> for the physical NRM model or <code>wt × exp(log_gaia_lr)</code> for the photocentre-only model. Preserve the correlations within each row.'))
page('Initial conditions','Constructing the paired systems','Each pair shares the same primary A, planet b, intermediate stellar companion c, and orbital phases. The four-body member adds the wide star B. We reserve lowercase c for the intermediate companion throughout.',
T('''Body or angle|Pilot prescription|Next sensitivity test
Primary A|Drawn stellar mass, radius 1.99 solar radii, rotation period 7 d.|Vary early radius, spin rate and spin direction.
Planet b|1.84 Jupiter masses, 16.9 Earth radii, circular orbit at 3 au, spin period 10 h.|Sample 1–5 au and small nonzero eccentricities.
Intermediate c|Joint draws of mass, semimajor axis and eccentricity. Initial inclination to b fixed at 10°.|Allow different formation distributions and disk orientations.
Wide star B|0.15 solar masses, 730 au, e = 0.7. Inclination to b uniform from 40° to 140°.|Use a wide-orbit posterior from imaging and relative motion.
Angles|Random mean anomalies and nodes. The stellar argument of periastron plus π was reused for c.|Randomize the argument in the new frame as a control.'''),
h('From posterior rows to orbits'),
p('The script <code>draw.py</code> sampled 96 rows with replacement using seed 914276. Rows 0–31 are the main pairs. Rows 32, 33, 35 and 49 form a separate targeted set. Other rows are available for follow-up. The reference plane is the initial planetary orbit. The code uses Jacobi elements and shifts the system to its centre of mass.'),
eq('cos I<sub>cB</sub> = cos i<sub>c</sub> cos i<sub>B</sub> + sin i<sub>c</sub> sin i<sub>B</sub> cos(Ω<sub>c</sub> − Ω<sub>B</sub>)'),
p('Here both inclinations refer to the initial planet plane. The sky inclination on page 2 is a different quantity. The sampled angle of B is not its inclination relative to c. The file <code>matched.csv</code> includes the derived angle I<sub>cB</sub>.'),
h('How much of a secular cycle was covered?'),
eq('t<sub>B→c</sub> ≈ [8 / (15π)] a<sub>B</sub>³ (1 − e<sub>B</sub>²)<sup>3/2</sup> / (M<sub>B</sub> P<sub>c</sub>)'),
p('With au, solar masses and years, this planning estimate has a median of 1.07 Myr and a range of 0.39–2.71 Myr for the first 32 rows. The 10 kyr runs mainly test early instability. Even a 1 Myr screen may end before the first large excursion.'),
box('The assumed orbit of B follows the fiducial setup of Yang et al. [1]. It does not enforce the observed position angle or separation at the observing epoch. Reusing present-day elements in a new frame is a modelling choice.'))
page('Matched windows','How often did c move inward?','For each pair, retain the same number of outputs from both runs, ending at the shorter record. This removes the advantage of a longer search window within each pair. The early stopping rule still limits the interpretation.',
p('Of 32 pairs, 18 began with q<sub>c</sub> = a<sub>c</sub>(1 − e<sub>c</sub>) above 10 au. The other 14 already lay inside the reference boundary. We chose the threshold after inspecting the pilot. It is a descriptive diagnostic rather than a physical migration criterion.'),
plot('pairs','Figure 2. Each vertical line joins two runs from the same initial draw. The horizontal axis gives zero-based pair IDs ordered by initial periastron. Overlapping points indicate little difference between runs.'),
T('''Event within the shared record|No B|With B|With B (%)
Increase in e<sub>c</sub> above its initial value by more than 0.1|0/18|11/18|61.1
Minimum q<sub>c</sub> below 10 au|0/18|8/18|44.4
Minimum q<sub>c</sub> below 9 au|0/18|6/18|33.3
Minimum q<sub>c</sub> below 8 au|0/18|3/18|16.7
Planet eccentricity above 0.4|0/18|7/18|38.9'''),
p('The median paired difference in minimum q<sub>c</sub> was −4.51 au, calculated as the value with B minus the value without B. All eight crossings inside 10 au recurred when the fixed step was halved. Only the eight positive cases were rerun, so missed crossings among the negatives remain unmeasured.'),
box('The exact binomial 95% interval for 8/18 is 21.5%–69.2%. It describes counting uncertainty under a fixed sampling design. It excludes the effects of threshold selection, model uncertainty and numerical error. It is not an interval for hot-Jupiter occurrence.'))
page('Time ordering','Excitation preceded scattering','Four additional pairs with relatively short estimated forcing times were integrated directly for up to 0.5 Myr. IAS15 included relativistic precession and tides from the beginning. These deliberately selected cases test the sequence of events.',
plot('case32','Figure 3. Case 32. The dotted lines mark the first saved values with q<sub>c</sub> below 10 au and e<sub>b</sub> above 0.4. Short-lived oscillations near scattering should be interpreted as osculating elements.'),
T('''ID|q<sub>c</sub> &lt; 10 au (kyr)|e<sub>b</sub> &gt; 0.4 (kyr)|I<sub>bc</sub> at crossing|Loss (kyr)|Peak e<sub>b</sub>, no B
32|92.8|112.4|12.2°|130.3|0.111
33|262.4|288.8|13.1°|294.0|0.130
35|235.2|276.0|9.5°|294.2|0.227
49|102.4|132.8|9.2°|157.2|0.175'''),
p('In all four cases, c moved inward before the planet first crossed the eccentricity threshold. The planet and c were still nearly coplanar at the second crossing. Full histories were saved about every 400 years, so the first saved crossing can lag an earlier excursion. The controls retained their planets through 0.5 Myr.'),
box('<b>Meaning of loss.</b> At a distance greater than 100 au from A, the planet was unbound in the two-body approximation relative to A. Test the barycentric energy and outward motion before calling this escape from the multiple system.'))
page('Numerical replication','Why the four candidates changed outcomes','The switched integrations produced four candidates with a<sub>b</sub> below 0.1 au and e<sub>b</sub> below 0.1. None met both criteria again in the extended half-step checks or in integrations that used IAS15 from the start.',
T('''ID|B present?|Switched a (au)|Half-step check|Direct result and time (kyr)
1|Yes|0.03697|Disruption threshold|Bound at 1.92 au · 1,000
12|No|0.02746|Bound, no capture|Wide orbit · 27.8
20|Yes|0.02828|Bound, no capture|Unbound from A · 796.6
31|Yes|0.03957|Bound, no capture|Unbound from A · 416.6'''),
plot('case20','Figure 4. Case 20. The two fixed steps apply to the Newtonian segment before switching to IAS15. The grey track uses IAS15 throughout. The final excursion exceeds the plotted range.'),
p('In the direct run, c passed inside 10 au at about 727.6 kyr. The planet reached e<sub>b</sub> above 0.4 at 784.0 kyr with I<sub>bc</sub> near 14.8°. It became unbound from A by 796.6 kyr. The switched branch instead met the hot-Jupiter criterion at 797.3 kyr.'),
p('In case 12 without B, the recorded minimum planetary periastron was about 0.01374 au. The disruption threshold was 0.01372 au. A margin of roughly 0.1% requires resolving the actual close passage and testing the disruption prescription.'),
box('Halving the step also changes when the switch occurs. The spin state is initialized at the switch. These tests combine phase sensitivity, omitted early forces and numerical error. A divergent trajectory alone does not identify the cause.'))
page('Independent checks','Case 1 did not reproduce the observed scale','The switched result of 0.03697 au was close to the observed 0.0367 au. Direct integration from the beginning left the planet at 1.92 au after 1 Myr. An apparent match in one trajectory is insufficient evidence for a formation history.',
T('''ID|Direct integration without B|Direct integration with B|Candidate branch
1|3.000 au at 1 Myr|1.921 au at 1 Myr|With B
12|Wide orbit at 27.8 kyr|Disruption limit at 27.0 kyr|Without B
20|3.001 au at 1 Myr|Unbound from A at 796.6 kyr|With B
31|2.999 au at 1 Myr|Unbound from A at 416.6 kyr|With B'''),
plot('one','Figure 5. Direct integrations for case 1. The upper panel follows the periastron of c and the lower panel follows the planet’s semimajor axis. Histories were saved at approximately 200-year intervals.'),
p('The maximum sampled planetary eccentricity rose from 0.210 without B to 0.828 with B. In the four-body case the minimum recorded periastra were 6.54 au for c and 0.357 au for b. At the end of the run the planet retained an eccentricity of 0.678.'),
p('The final 1.92 au orbit could still evolve. Continue the integration with the same physical forces and a saved spin state before assigning a long-term fate. Check for changes in orbital energy during each passage of c.'),
box('The four pairs were selected because they produced candidates. Zero replications in this selected set cannot be used to infer a zero formation rate in the population.'))
page('Integration audit','Separate numerical flags from physical events','Record the exact time at risk in each branch. A warning in the Newtonian screen, a numerical failure, and an astrophysical loss have different meanings and must remain separate in the event table.',
T('''Stage|Implementation|Use of the output
Short direct trial|32 pairs with IAS15, ε = 10⁻⁹, up to 10 kyr. Checks every 20 yr.|25 controls and 24 runs with B reached the horizon. Neither group produced a hot Jupiter.
Newtonian screen|WHFast, 0.15 yr step, checks every 200 yr, up to 1 Myr.|Stop at the first flag. The last output is an intermediate state.
Switched follow-up|Only flags after 10 kyr. IAS15, ε = 10⁻⁸, up to 20 kyr more.|Restart from Cartesian states. Dissipation is absent before the switch and spins begin along the original normal.'''),
p('The screen stops if e<sub>b</sub> exceeds 0.55, |a<sub>b</sub> − 3 au| exceeds 0.5 au, q<sub>c</sub> falls below 7 au, or relative energy drift exceeds 0.003. Of the 32 branches without B, 8 flagged early, 18 did not trigger and 6 entered follow-up. With B the counts were 9, 10 and 13.'),
h('Relativity, tides and spin'),
eq('τ = 1 / (2 n₀ Q)　　 I = κ M R²　　 r<sub>dis</sub> = 2 R<sub>b</sub> (M<sub>A</sub> / m<sub>b</sub>)<sup>1/3</sup>'),
p('The REBOUNDx forces were <code>gr</code> and <code>tides_spin</code>, with the speed of light set to 63,241.077 au/yr. For A and b respectively, the initial Q values were 10⁷ and 10⁴, Love numbers 0.03 and 0.5, and inertia coefficients 0.08 and 0.25. The initial mean motion sets a constant lag. Effective Q changes as the orbit evolves.'),
h('Changes required before scaling up'),
li('Identify the pair that triggers <code>exit_min_distance</code>. The distance limit applies to all pairs. Distinguish a tidal passage near A, direct impact, and close approach to another body.','Locate pericentre with finer time resolution. Store the full orbital and spin state around capture. Continue past the first qualifying orbit to measure survival.','In conservative tests, track energy and angular momentum. With tides, track total angular momentum including spin and account for dissipated energy.'),
box('The pilot uses an instantaneous a–e threshold. It does not require retrograde stellar obliquity, sustained circularization, or survival to the observed system age.'))
page('Experimental design','Measure survival at a common age','Design the next campaign around two questions. Does B increase the chance of early excitation? Does it also increase the number of surviving hot Jupiters at a fixed age T? Define both outcomes before inspecting new trajectories.',
h('Primary paired estimand'),
eq('Δη(T) = Σ w<sub>j</sub> [Y<sub>j</sub>(B,T) − Y<sub>j</sub>(no B,T)] / Σ w<sub>j</sub>'),
p('For the survival endpoint, Y equals one if the planet remains bound and meets the hot-Jupiter criterion at T. Report first attainment, survival, and retrograde survival separately. Average phase replicates within each draw. Bootstrap independent draws as paired clusters. Use equal weights after weighted resampling unless a separate importance correction is justified.'),
p('Treat disruption, collision and escape as competing events. Report cumulative incidence and list numerical failures separately. The screen depends on orbital state, so conventional independent-censoring assumptions are inappropriate.'),
h('What would distinguish the mechanisms?'),
T('''Pathway|Measurements to store|Evidence against this interpretation
Eccentricity cascade|e and q of c, e of b, mutual angle, relative apsidal angle and passage-by-passage changes in energy and angular momentum.|Excitation precedes the response of c, or the same path occurs equally often after B is removed.
Large-inclination secular forcing|Orbit normals, nodes, arguments of periastron and correlated inclination–eccentricity cycles.|Low mutual inclination throughout initial excitation with dominant impulsive energy changes.
Direct scattering|Pairwise distances and velocities, hierarchical binding energies, flips and escape times.|Smooth sustained evolution with no corresponding encounter or energy jump.'''),
h('Match the observables'),
p('Compute the true obliquity from the stellar spin and the angular momentum of b. Project the final configuration toward the observer before comparing it with transit geometry, asteroseismology and the Rossiter–McLaughlin angle. Require c and B to satisfy the present astrometry at the same epoch.'),
box('When using the present posterior to propose initial conditions, account for the proposal distribution. Applying the same observational information twice as independent evidence would bias the inferred histories.'))
page('Next simulation campaign','A staged design for the first production run','Start with 24 independent systems, four phase replicates per system and two paired branches. These 192 trajectories test the workflow and computational cost. A later precision target should determine the final sample size.',
h('Stage A · Isolate the numerical effects'),
li('Reproduce cases 1, 12, 20 and 31. Hold the physical switch epoch fixed while halving the pre-switch step. Then hold the step fixed and vary the switch epoch. Add an uninterrupted IAS15 reference.','Repeat near-neighbour phases and inspect statistical agreement. Record energy drift before the first encounter, minimum resolved distance, accumulated tidal loss, and the first divergence in fate.','Test restarts by comparing a continuous integration against a saved and reloaded state over a short interval. Verify spin vectors, lag parameters, force registration, units and particle identities.'),
h('Stage B · Vary the astrophysics'),
T('''Factor|Suggested comparisons|Question
Orbit of c|Photocentre-only and physical NRM draws. Include an independent formation prior.|How much does the tentative interferometric signal affect the inferred pathway?
Orbit of B|Fiducial orbit, then imaging-conditioned draws. Compare uniform angle and uniform cosine.|Does the result depend on a favourable outer phase or inclination?
Young planet|Vary 1–5 au, low eccentricity and disk tilt. Preserve phase pairing.|Which systems were already unstable before B mattered?
Tides and loss|Vary initial planetary Q from 10⁴ to 10⁶, radius and disruption prescription.|Is capture robust to dissipation and disruption physics?'''),
h('Stage C · Extend the time baseline'),
p('Use common output ages, for example 1, 10, 50 and 400 Myr. Estimate cost separately for stable, scattering and tidally captured systems. The post-capture period becomes very short. Avoid extrapolating wall time from a stable 3 au orbit.'),
box('A credible migration claim requires a stable paired survival difference under independent phase draws and physical models. If only excitation is robust, make that the central result and report the limits on later evolution.'))
page('Reproducibility','Rebuild the analysis before rerunning orbits','Use the companion archive HAT-P-7_Postdoc_EN.zip. Work on a copy. The archived CSV files and trajectories are sufficient for the figures. No new telescope downloads or long integrations are needed for the first check.',
h('1　Run the saved-data audit from the archive root'),
code('''export OPENBLAS_NUM_THREADS=1
cd cascade
python compare.py
python metrics.py
cd ../postdoc
python audit.py
python english.py'''),
p('The tested environment used Python 3.12, REBOUND 4.6.0 and REBOUNDx 4.6.2. See <code>requirements.txt</code> and <code>START_EN.txt</code>. The report renderer additionally needs WeasyPrint, Pango and fonts. Analyse the CSV files independently if the renderer is unavailable.'),
T('''File|Check before interpreting the result
cascade/draws.csv|k is a zero-based row number. source indexes the input posterior. IB and inc are in degrees. The phase and node fields are in radians.
cascade/paired.csv|64 rows, one for each branch of 32 pairs. Keep early_flag, no_trigger and bound separate.
postdoc/matched.csv|18 rows. q0 and q1 are the minimum q of c without and with B. common_yr is the nominal shared duration.
postdoc/direct_checks.csv|Check both branches of IDs 1, 12, 20 and 31. Compare status, t, aend and eend. Negative aend denotes a hyperbolic osculating orbit.
joint/weighted.csv.gz|Preserve the sample labels. The KPF block and the combined baseline block each have their own normalized weights.'''),
h('2　Run a small test in fresh directories'),
code('''cd ../cascade
python run.py smoke_32 32 10000 20 1e-9
python fast.py screen_32 32 150000 0.1 2'''),
p('Arguments give the directory, IDs, horizon in years, check interval or fixed timestep, and IAS15 tolerance or worker count. The pilot scripts assume Linux fork semantics. In a spawn-based environment pass the output directory explicitly to workers.'),
box('Archive seeds, initial Cartesian states, solver settings, versions, termination reasons and restart snapshots. Compare the early low-eccentricity phase before interpreting differences after an encounter.'))
page('Research handoff','Deliverables for the first six weeks','Use the sequence below as a starting plan. Decide how far to scale the experiment after measuring runtime, failure modes and the frequency of informative outcomes.',
T('''Period|Work|Deliverable and decision
Week 1|Verify the observational priors, weight normalization and pair IDs. Rebuild Figures 1–5.|Reproduce 8/18 versus 0/18 and document every denominator and time window.
Week 2|Add close-passage logging, spin snapshots and restart tests.|A case-by-case account of the first divergence, energy behaviour, and termination labels.
Weeks 3–4|Run phase replicates and vary the NRM and wide-orbit assumptions.|Paired differences, between-phase dispersion, competing outcomes and runtime distributions.
Weeks 5–6|Extend representative systems and compare final-state observables.|A feasibility memo for a larger campaign, with explicit limitations and a compute budget.'''),
h('What the first manuscript could establish'),
p('A defensible observational result would quantify how the allowed intermediate orbit changes the probability of approaching instability. A stronger formation claim would require showing that the additional encounters produce surviving, misaligned hot Jupiters at a higher rate. Keep those claims separate in the abstract and conclusions.'),
h('Reading list and provenance'),
'''<ol>
<li><a href="https://doi.org/10.3847/1538-4357/add5f7">Yang, Su &amp; Winn (2025), ApJ 986, 117.</a> Consult Table 2, Section 3 and Figures 8–12 for the fiducial model and the 400 Myr four-body experiment.</li>
<li><a href="https://arxiv.org/abs/2511.10726">Yang &amp; Su, An Analytical Model for the Eccentricity Cascade.</a> Connect the forcing timescale to the onset of S-type instability.</li>
<li><a href="https://arxiv.org/abs/1604.05744">Kraus et al. (2016), Table 2.</a> Archival Keck contrast limits. Avoid counting the published limit and its underlying closure phases twice.</li>
<li><a href="https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt">Pecaut &amp; Mamajek dwarf sequence.</a> Source of the exploratory luminosity calibration.</li>
<li><a href="https://rebound.readthedocs.io/en/latest/">REBOUND</a> and <a href="https://reboundx.readthedocs.io/en/latest/effects.html">REBOUNDx effects</a>. Match the installed versions when checking integrators, units, GR and tidal parameters.</li>
</ol>''',
box('<b>Data credits.</b> ESA/Gaia/DPAC and the Keck Observatory Archive. This guide reports a pilot analysis of the project’s stored products. It does not independently validate the astrometric calibration, NRM detection or primordial orbit distribution.'))
exec(Path('../batch/pages.py').read_text())
style='''@page{size:A4;margin:0}*{box-sizing:border-box}body{margin:0;font-family:Lato,"DejaVu Sans",sans-serif;color:#183549;font-size:10.7pt;line-height:1.39}section{height:297mm;padding:15mm 17mm 16mm;position:relative;break-after:page}section:last-child{break-after:auto}header,footer{color:#41677a;font-size:8.5pt;font-weight:bold;letter-spacing:.85px}header{border-bottom:1px solid #a9cdca;padding-bottom:3mm}span{float:right}em{font-style:normal;color:#de7847;margin:0 4px}b,a,h2{color:#096e6a}h1{font-size:23pt;line-height:1.13;margin:6mm 0 4mm;letter-spacing:-.5px}h2{font-size:14pt;line-height:1.15;margin:4.7mm 0 2.2mm}p{margin:2.9mm 0}aside,.lead,.eq,pre{padding:3mm 4mm;background:#ecf5f3;margin:3mm 0}.lead{font-size:11.7pt;color:#095d59;border-left:3px solid #08756e}aside{background:#fff3e6;color:#743914;font-size:10.4pt}.eq{font:11pt "DejaVu Sans";text-align:center}table{border-collapse:collapse;width:100%;font-size:9.9pt;line-height:1.32;margin:3.2mm 0}th,td{padding:2mm 2.4mm;text-align:left;vertical-align:top;border-bottom:.6pt solid #d8e5e7}th{background:#17455a;color:white}tr:nth-child(odd){background:#f2f7f8}th{white-space:nowrap}td:first-child{font-weight:bold}img{display:block;width:95%;margin:2mm auto}small{display:block;color:#50697a;font-size:9.3pt;line-height:1.36}footer{position:absolute;bottom:10mm;left:17mm;right:17mm;border-top:1px solid #c6dada;padding-top:2mm}li{margin:1.7mm 0}ol,ul{padding-left:6mm}pre,code{font:9pt/1.43 "DejaVu Sans Mono";color:#17455a}sub,sup{line-height:0}section:nth-child(5) img{width:88%}section:nth-child(11){font-size:10pt;line-height:1.32}section:nth-child(11) pre{margin:2mm 0;padding:2mm 3mm}section:nth-child(11) td:first-child{white-space:nowrap}'''
txt='<!doctype html><html lang="en"><meta charset="utf-8"><title>HAT-P-7 | Testing the eccentricity cascade — Postdoctoral research guide</title><style>'+style+'</style><body>'+''.join(pages)+'</body></html>'
txt=txt.replace('　','  ')
Path('english.html').write_text(txt)
HTML(filename='english.html').write_pdf('HAT-P-7_Postdoc_EN.pdf')
