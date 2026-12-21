Gaia DR4 pulsating-star LTTE candidate screening
Prepared 2026-11-14. These are prospective targets, not DR4 detections.

FILES AND COUNTS
Gaia_DR4_pulsator_candidates.csv: 237 distinct stars: 236 delta Scuti and AQ Col (sdB).
Gaia_pulsator_partial_orbits.csv: 32 stars: 26 delta Scuti and 6 RR Lyrae.
Gaia_DR3_pulsator_benchmarks.csv: 50 delta Scuti stars with existing DR3 astrometric NSS evidence.
Gaia_pulsator_complex_systems.csv: 3 otherwise-selected systems with known luminous multiplicity.
Gaia_pulsators_full_screening.csv: all 463 orbit rows, 461 distinct stars, including exclusions.

SCOPE AND INPUTS
This is a literature-LTTE sample crossmatched and screened with actual Gaia DR3 catalogue values.
It is not an all-sky census of every pulsator or every published timing companion.
Murphy et al. 2018: J/MNRAS/474/4322, tables orbits1/orbits2; 339 retrieved orbit rows in
337 stars. The paper advertises 341 binaries; the present retrieved tables do not reproduce
that total, so completeness at that level is not claimed. DOI:10.1093/mnras/stx3049.
Murphy et al. 2020: J/MNRAS/493/5382/table2, 10 additional Kepler stars.
Dholakia et al. 2025: DOI:10.1093/mnras/stae2551, Table 2, 24 solved TESS timing orbits.
The 29 additional unsolved systems in that paper are not included.
Hajdu et al. 2021: https://arxiv.org/abs/2105.03750, Table 1, 87 RR Lyrae candidates;
coordinates from https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/blg/rrlyr/ident.dat.
Otani et al. 2022: DOI:10.3847/1538-4357/ac3a72, Table 5, AQ Col.
Otani et al. 2026: https://arxiv.org/abs/2611.10959, Table 4 timing refits of two
already RV-confirmed sdB binaries; neither passes this astrometric screening.
The sdB subset is representative, not exhaustive. No white-dwarf, pure gamma Dor,
SPB or beta Cephei catalogue has been systematically screened here.

Gaia DR3: VizieR I/355/gaiadr3, queried within 3 arcsec of literature coordinates.
RR distances: Bailer-Jones et al. 2021, I/352/gedr3dis geometric-distance posterior.
RR identity check: Gaia DR3 I/358/vrrlyr pulsation periods, matched by exact source ID.
Raw responses are retained in the archive. IDs are decimal strings: import as TEXT
in spreadsheet software, which otherwise can irreversibly round 19-digit source IDs.

SELECTION
1. Counterpart separation <=0.5 arcsec, without a second source within 0.5 arcsec.
   We use the smaller of the direct separation and the separation after Gaia proper
   motion propagation from J2016 to J2000, because input coordinate epochs differ.
   Both separations and neighbour counts are retained. This is not a formal match probability.
2. Gaia 5- or 6-parameter solution, >=12 visibility periods, IPD multi-peak fraction <=10%.
   RUWE is recorded, not thresholded: a real orbit can increase RUWE.
3. delta Scuti/sdB: positive parallax S/N >=5; distance=1000/parallax_mas, no zero-point correction.
   RR Lyrae: geometric-distance fractional half-width (d84-d16)/(2*d50) <=0.30 and
   Gaia pulsation period agreeing with OGLE within 0.1%.
4. PB1 timing or RR quality Q1. Exclude PB2, multiple listed timing orbits, and
   fractional a1*sin(i) uncertainty >30% where available. Uncertainties unavailable
   in the retrieved Murphy2018 tables are flagged, not assumed zero.
5. Conservative-distance amplitude/precision proxy >=3 (definition below).
6. Main list: orbital period <=5.5 years (DR4's 66-month baseline).
   Partial-orbit extension: 5.5<P<=11 years, requiring joint LTTE/astrometric modelling.
7. An existing DR3 NSS astrometric flag moves an otherwise-selected short-period
   target into benchmarks. This flag can denote acceleration; orbital agreement has
   NOT been verified and this is not a statement that the LTTE orbit is confirmed.
8. Known SB2/SB3 systems found in the supplementary literature check are flagged;
   three otherwise-main-list targets are separated for photocentre modelling.
   This multiplicity check is not exhaustive. References:
   DOI:10.1051/0004-6361/201730694; DOI:10.1051/0004-6361/202039389;
   https://academic.oup.com/mnras/article/450/3/2764/1054730.

RANKING AND PHYSICAL LIMITATIONS
alpha1_sini_uas = 1e6 * (a1*sin(i) in AU) / distance_pc.
Timing a1*sin(i)/c in seconds is converted using 499.004783836 seconds per AU.
sigma_dr4_scaled_uas = max(10, 1000*DR3_parallax_error_mas*sqrt(34/66)).
The 10 microarcsec floor is an adopted screening floor, not a DR4 performance guarantee.
amplitude_precision_proxy = alpha1_sini_uas / sigma_dr4_scaled_uas.
proxy_at_distance_p84 uses the upper distance bound, and controls selection and sorting.
Priority A: this proxy >=5 and period outside +/-10% of one year; B: other main selections.
Priority C: partial-orbit extension. These labels are ranking categories, not probabilities.

THIS PROXY IS NOT ORBITAL SIGNAL-TO-NOISE. Parallax error is not the orbit-amplitude
error; scanning geometry, orbital phase, eccentricity and parameter covariances are
not simulated. One-year periods, long periods and short-period sampling need care.
Gaia measures the photocentre, not the pulsator's barycentric orbit:
alpha_ph = a_rel/d * abs(B-beta), where B=M2/(M1+M2) and beta=F2/(F1+F2).
The timing scale is a1*sin(i)/d = B*a_rel*sin(i)/d. Thus luminous companions can
strongly suppress the Gaia signal. The listed scale assumes a faint companion and
does not determine inclination. Mass-function values >=0.45 Msun are flagged as
potentially luminous companions (a heuristic, approximately q=1 for M1=1.8 Msun).
No all-object flux ratios or completeness-corrected confirmation probability were derived.
Gaia single-star parallax can itself be biased by orbital motion. RR geometric
distances are prior-dependent; the distance filter does not remove that limitation.
RR Lyrae phase changes and Blazhko modulation can mimic timing signals. AQ Col may
be hierarchical. Existing RV confirmations are not ruled out in the main sample:
the label concerns a new Gaia astrometric test, not discovery of a new binary.
Published timing solutions are retained; this is not an update of all orbital fits.

COLUMN NOTES
ra/dec: input catalogue degrees; gaia_ra_deg/gaia_dec_deg: Gaia DR3 J2016 degrees.
period_d: binary orbit days; pulsation_period_d: RR pulsation period days.
asini_au: pulsating component's projected barycentric orbital semimajor axis, AU.
timing_error_au: symmetric error, or larger asymmetric error when available.
ecc: eccentricity; omega_rad: argument of periastron radians; t0_bjd: epoch as
supplied by the source; consult the original publication before phase propagation
(HJD/BJD and time-scale conventions differ). Some sources do not supply these fields.
distance_p16_pc/distance_p84_pc: RR posterior percentiles; for other classes these
are inverse-parallax +/-1-sigma bounds, not Bayesian posterior percentiles.
Gmag: Gaia G magnitude; parallax and its error: mas; angular orbit scales: microarcsec.
DR4_orbital_cycles: 5.5*365.25/period_d; not an actual observation count.
gaia_dr3_nss_flag bits: 1 astrometric, 2 spectroscopic, 4 eclipsing.
mass_function_msun: published value; mass_function_recomputed_msun: asini^3/P_year^2.
Five rows differ by >15%; flagged for original-fit checks. Posterior summaries need
not satisfy nonlinear transformations exactly. The published value is not overwritten.
cautions and exclusion_reasons: semicolon-separated machine-readable flags.
Empty values mean unavailable, not zero. Full-screening rows can represent multiple
orbits of one star; the main CSV has 237 unique Gaia IDs.

REPRODUCIBILITY
Unzip the archive, then from its root run: python3 pulsators/select_dr4.py
This uses cached catalogue responses and parent JSON, needs Python standard library
only, and rewrites the result CSVs. The acquisition scripts and raw source responses
are included for provenance. Gaia matches and derived quantities were checked;
selection counts and unique main-list IDs were validated. DR4 data have not been used.
