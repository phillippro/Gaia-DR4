# Can outer planets explain stellar obliquity?

**Research draft for AJ · 30 December 2026**  
[Read the manuscript (PDF, 16 pages)](paper/Gaia_DR4_Obliquity.pdf) · [Line-numbered PDF](paper/Gaia_DR4_Obliquity_review.pdf) · [Tables and reproducibility code](paper/) · [Download the LaTeX package](paper/Gaia_DR4_LaTeX.zip?raw=true)

**Gaia DR4 · 28 December 2026 · exploratory analysis**

[Host table](mutual_inclinations/results/host_crossmatch.csv) · [Gaia epoch search](epoch_study/) · [Mutual inclinations](mutual_inclinations/) · [Dynamical tests](mutual_inclinations/dynamics/) · [Offline reproduction](REPRODUCE.md)

**We find no clear association between projected stellar obliquity and either the frequency of astrometric motion or the minimum tilt of the outer orbit.** The true orbital geometry remains uncertain. A narrow family of surviving massive perturbers would have been easier to detect than the data suggest.

| Question | Evidence | Interpretation |
| --- | --- | --- |
| Do more misaligned systems show motion? | [5/74 above 30° versus 11/188 at or below 30°](epoch_study/results/association.csv), Fisher p = 0.778 | The Gaia epoch fits use no outer RV measurements. A motion flag alone cannot confirm a planet. |
| Does inner–outer tilt track projected stellar obliquity? | [Nine published planet pairs](mutual_inclinations/results/joint_pairs.csv), Spearman ρ = +0.017, exact two-sided p = 0.982 | These joint fits include RVs. The unknown inner node usually leaves only a lower bound on the mutual inclination. |
| What can Gaia alone constrain? | [16 flagged systems](mutual_inclinations/results/astro_orbits.csv), median rank correlation +0.22 across orbit and angle draws, central 95% range −0.20 to +0.61 | Conditional on one dark companion per signal. Partial orbits and stellar companions limit the inference. |
| Would surviving perturbers have been visible? | [13 selected hosts](mutual_inclinations/dynamics/matched_checks.csv), one observed flag versus 9.31 or 0.51 expected under two simulations | Each trial assumes one companion per host, with a period of 1.41–5.66 years and a log-uniform mass of 1–10 or 0.1–0.55 Jupiter masses. These are conditional predictions for low-mass inner systems. |

The host table keeps Gaia identifiers as text. The samples overlap. Adding their counts would double-count systems. The [selection table](epoch_study/results/selection.csv) records exclusions and preserves non-detections. Use `sh check.sh` to check the saved analysis offline in the [documented environment](REPRODUCE.md).

## Initial catalogue screen

A search of 303 hosts recovered two astrometric candidates in Gaia's exoplanet candidate table. Searches of the Gaia RV tables and two papers expanded the list to 24 systems worth checking. The list mixes planets, heavier companions and uncertain solutions. Its size measures catalogue overlap. It cannot estimate companion occurrence or establish a cause of misalignment.

[Review the 24 systems](results/shortlist.csv) · [Inspect all 303 hosts](results/host_screen.csv) · [Compare published geometries](results/geometry.png)

### What the data say

For HAT-P-11, the inner orbit is close to polar relative to the projected stellar spin. Its outer companion has a published mass of 1.98 Jupiter masses, eccentricity 0.568 and a minimum orbital tilt of 32.3 degrees. This is a strong target for testing a perturbation history. In WASP-8, the projected obliquity is −143 degrees but the minimum orbital tilt is only 7.3 degrees. A large actual tilt remains possible. A wide stellar companion also complicates attribution. In π Men, several fits disagree on the outer inclination. The published joint solution gives a minimum tilt of 24.75 degrees.

The [comparison figure](results/geometry.png) shows the 12 hosts shared with [Espinoza-Retamal et al., Table B2](https://arxiv.org/html/2612.06423v1#A2.T2). This includes two systems used as checks in that paper, π Men and HAT-P-11, in addition to ten hot-Jupiter hosts. The figure uses preferred TEPCat values of signed λ for illustration. See [the individual estimates](results/angle_measurements.csv) for competing measurements. Three of the twelve outer mass medians exceed 13 Jupiter masses, and HAT-P-2 c has an interval spanning this threshold. Use mass posteriors for a planet-only analysis. The catalogue step uses published fits. The [epoch study](epoch_study/) and [Gaia-only analysis](mutual_inclinations/) fit the visits separately.

### How the match was made

1. [NASA Exoplanet Archive PS](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) provided 234 distinct hosts with a published projected or true angle after excluding entries with only limits. All literature rows were searched. Only 65 hosts had at least one physical, non-limit true angle in this source. Planet periods came from default PS rows with five missing periods supplied by PSCompPars.
2. [TEPCat via SOCat](https://www.stellarobliquity.com/tepcat/obliquity) added 69 hosts using preferred numerical records, normalized names and explicit aliases. The mirror is based on the 5 October 2026 TEPCat snapshot with additions. Twenty labels could not be linked and were excluded. See [name audit](results/tepcat_links.csv). The host sample includes some transiting brown dwarfs. TEPCat supplements hosts absent from the NASA angle sample. At common hosts the reference planet list follows NASA. Where a host has multiple planets or measurements, angle lists are not paired. Use the linked observations and original papers before fitting. The 3D angle of −4 degrees in one NASA entry for Kepler-1115 was dropped as unphysical.
3. All joins to Gaia used exact decimal source identifiers. For the nine hosts lacking DR4 IDs in PS, we checked counterparts with matching DR3 identifier numbers in the DR4 source table. The raw position differences were below 0.54 arcsec, the offsets perpendicular to the reported proper motions were below 0.001 arcsec, and the G magnitudes agreed to within 0.031 mag. [ID checks](results/id_checks.csv) record this extra step. Import source_id as text when opening CSV files.
4. The [ESA DR4 catalogue](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_cu9pvp/sec_cu9pvp_dpacp292/) returned 141 rows for 138 hosts. Of these, 137 are transit rows, including legacy entries, and the two spectroscopic entries match the inner periods of WASP-18 and KELT-1. The two astrometric entries are π Men and TOI-677. The latter is flagged OrbitalPoorlyConstrained. See [candidate matches](results/candidate_matches.csv). Transit-only matches supply no astrometric evidence for an outer companion.
5. The pilot definition of a longer orbit was P ≥ 100 days and ≥ 5 times the shortest period with an obliquity measurement at that host. The [RV tables](results/rv_entries.csv) contributed 18 hosts, of which π Men also has an astrometric candidate. The combined count falls from 19 to 17 if the floor rises to one year. The RV-constrained solutions incorporate prior information on known planets. Their presence does not imply independent astrometric recovery. Different fits or slots may describe the same body. NASA and NSS inclination fields used here are in degrees. The Gaia RV-table inclination fields were converted from radians.
6. [Espinoza-Retamal et al.](https://arxiv.org/html/2612.06423v1) and [Dai, Wang & Li](https://arxiv.org/html/2612.10883v1#S2.F1) add five distinct review hosts beyond the archive search. These are K2-232, TOI-1130, TOI-778, WASP-22 and WASP-99. Literature entries were matched at host level, independently of the archive period cut. The joint columns use [published estimates and uncertainties](results/published_joint_fits.csv) from Table B2. Dai's rounded Figure 1 values refer to the innermost transiting planet, which differs from the planet with a measured angle in TOI-1130. The two papers share data. Do not multiply their likelihoods.

### A test of the perturbation hypothesis

Compare the fraction of misaligned systems versus outer forcing among **all** suitable obliquity hosts. Prioritize systems where stellar tides are weak and separate hot Jupiters from smaller planets and compact multis. Estimate the probability of detecting each type of outer companion by injecting orbits into the actual Gaia and RV sampling. Retain non-detections and account for obliquity follow-up selection, stellar temperature, age, inner mass, scaled separation, stellar companions and survey sensitivity. The remaining 279 hosts have no selected entry in this search. Their outer architectures are unknown.

For a hierarchical pair the quadrupole precession scale is proportional to n_in (m_out/M_star) (a_in/a_out)^3 (1−e_out²)^(−3/2). This is a ranking variable. Inclination, angular momentum and spin coupling determine whether the orbit can actually tilt. Infer the true spin–orbit angle ψ through the projection likelihood for λ, and integrate over the unknown inner ascending node. A small minimum mutual inclination never establishes coplanarity.

Use secular integrations to test whether the companion could produce the observed distribution within the system age. Include competing precession, stellar spin evolution and tides. For high-eccentricity migration, test plausible pre-migration orbits as well as current ones. Compare against a primordial disk tilt, a stellar perturber and past scattering. The same surviving companion could have been scattered along with the inner planet. A stronger correlation in weak-tide systems with inclined, dynamically effective perturbers would support the hypothesis.

### Reproduction

From this directory run `python3 verify.py` to check frozen inputs, reproduce CSV and JSON results, and check host counts and selected published values. Run `python3 compare.py` to redraw the figure. Tested with Python 3.9.0, Matplotlib 3.5.1 and NumPy 1.24.4. The table calculation uses the standard library. See [queries and URLs](provenance.json) and [checksums](inputs.sha256). These are local research snapshots. Credit ESA/Gaia/DPAC, the NASA Exoplanet Archive, Southworth (2011, 2026), SOCat, the original angle measurements and both orbit papers in any follow-up.
