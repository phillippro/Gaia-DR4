# Observations and software

[Start here](README.md) · [Results](REPORT.md) · [Data selection and likelihoods](METHODS.md) · [Execution record](REPRODUCTION.md)

Use the [survey index](results/overview.csv) for a particular object. It gives literal source identifiers, the input to the reference comparison, changes from earlier fits and caveats. The [initial imaging inventory](results/all_targets.csv) predates some replacements. The [likelihood inputs](results/inventory_all.csv) give epoch counts, instruments and digests for the underlying 15 dynamical cases. Later reconstructions can have different counts. [Survey source code](scripts/survey_index.py) records each choice. The [source link index](provenance/reading.csv) maps external references to the section where each was used.

## Repositories

| Resource | Role |
|---|---|
| [phillippro/Gaia-DR4, brown-dwarfs](https://github.com/phillippro/Gaia-DR4/tree/main/brown-dwarfs) | Parent repository for the earlier companion analyses, host comparison and resolved Gaia sample. The local checkout at the time of this work had HEAD `ad07f9ee94ac6a89e1b7ea0919f4e9de0544633e` and additional working-tree material. The extended analysis in `evidence-survey` is local. |
| [phillippro/CD-35-2722](https://github.com/phillippro/CD-35-2722) | Separate case-study repository for CD−35 2722. |
| [kevinmhoy/Nature_Hoy-2026](https://github.com/kevinmhoy/Nature_Hoy-2026/tree/fd648c9d06069b0d3f45415f27a15a39435c8e8c) | Authors’ code and velocity tables associated with [Hoy et al.](https://doi.org/10.1038/s41586-026-10751-w). The [four pinned file identities](provenance/cd_hoy_source.csv) disambiguate revised parameter files. |
| [ε Indi checks at commit 770f1ab](https://github.com/phillippro/Gaia-DR4/tree/770f1ab16a9a784b001313a66a3a7505d5ae119f/brown-dwarfs/epsilon-indi-checks) | [Eight shared inputs](provenance/epsilon_overlap.csv) and [12 direct comparisons](results/host_indi_replay.csv). The two calculations use the same data. See Methods 120. |
| [Original HD 206893 A reduction](https://github.com/phillippro/Gaia-DR4/tree/90359cd1e0169e15730e90cedb4ce2149b37d736/rv-accelerations/HipDR4) | A historical checked-out reduction and [checksum list](https://github.com/phillippro/Gaia-DR4/blob/90359cd1e0169e15730e90cedb4ce2149b37d736/rv-accelerations/HipDR4/SHA256SUMS) for the Gaia transits. |

## Why Gaia epoch astrometry of HD 206893 A was initially missing

The first request failed while resolving `gea.esac.esa.int` (curl error 6), before there was an archive response. The first filename search missed a batch in `rv-accelerations/gaia_only/inputs/al/a102.parquet`. The [upstream batch](https://github.com/phillippro/Gaia-DR4/blob/90359cd1e0169e15730e90cedb4ce2149b37d736/rv-accelerations/HipDR4/al/a102.parquet) has the same reduced track. The [local retrieval record](../host-test-gaia/METHODS.md) documents what failed. The relevant source is HD 206893 = HIP 107412, Gaia `6843672087120107264`.

The [archived epoch response](provenance/gaia/206893.xml) was reduced separately. Of 96 fields of view, 56 survived the strict selection, comprising 476 CCD samples. All 56 transit IDs matched the cached positions. [Selected transits](provenance/gaia/206893_qc.csv) · [Comparison to cache](results/gaia_replay.csv) · [Expanded reduction checks](provenance/reductions.csv). The 51 accepted Gaia radial velocities are a separate observable. Do not add an independent likelihood for a source summary derived from the same astrometric visits.

### Gaia and earlier epochs

Use the ESA [epoch astrometry data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) and the actual transit angles, epochs and uncertainty convention. [Raw response digests](provenance/reductions.csv) and [reduced records](provenance/gaia/) cover the independently replayed sample. The [catalogue checks](provenance/catalogue/) compare fits and flags. The direct signed-sum example requires two-dimensional simultaneous positions. A single along-scan transit gives only one projection. [Read the test conditions](HOST_SUM.md).

The [local file list](provenance/local_sources.csv) and [supplemental list](provenance/additional_sources.csv) identify 38 inputs by project-relative path, byte count and SHA-256. These include data assembled in earlier work. The offline bundle contains selected analysis inputs. The large original archives and the complete local project trees are not bundled. The resolved-pair lists include the [paired systems](paired/targets.csv) and [extensions](extended/targets.csv). Use the identifiers of the actual measured light sources when cross-matching.

### Resolved spectra, imaging and astrometry

- The [ESO archive](https://archive.eso.org/) is the archive for the GRAVITY and CRIRES+ work. The candidate in [Hoy et al.](https://doi.org/10.1038/s41586-026-10751-w) motivated the tests on CD−35 2722 B. Methods 6, 8, 18–26, 34–36, 43 and 102–104 explain exposure selection, interferometric alternatives and the line profiles. Shared nights and alternative extractions enter separate comparisons.
- The HD 206893 models include the inner body c. See [Kral et al.](https://arxiv.org/abs/2511.20091), [the orbit and mass study](https://arxiv.org/abs/2612.00740), Methods 27–33 and the [combined astrometry and velocities](results/sky_velocity.csv). An image of c relative to A shares A’s displacement with B minus A.
- Gl 229 B is a resolved inner binary. See [Xuan et al.](https://www.nature.com/articles/s41586-024-08064-x), the [public interferometry and velocities](https://doi.org/10.5281/zenodo.13851639) and [Thompson et al.](https://arxiv.org/abs/2502.05359). Methods 9–10 distinguish the known pair from an additional body.
- [MAST](https://mast.stsci.edu/) supplies calibrated Hubble exposures for the resolved comparisons. See [Bedin et al.](https://arxiv.org/abs/2403.08865) for Luhman 16, and Methods 14, 15, 25, 28 and 73 for independent positions and the ε Indi binary.
- The [SDSS DR17 archive](https://www.sdss4.org/dr17/) supplies optical and infrared observations. [First query and files](results/sdss_files.csv), [further primaries](results/sdss_field_files.csv) and [optical records](results/sdss_op_files.csv) contain URLs, sizes and file checks. These 75 archive records refer to 72 distinct files. Their query tables and repeat views of observations should not be counted as distinct observing visits.
- [TESS](https://heasarc.gsfc.nasa.gov/docs/tess/data-products.html), [TESSCut](https://mast.stsci.edu/tesscut/docs/getting_started.html) and [ZTF](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html) provide independent imaging and photometry. See Methods 48–52 and 93–101 for dilution, centroiding and timing checks. A blended aperture by itself cannot identify the eclipsed body.

## Forecasts

The [20-system imaging audit plus CD−35 2722](results/image_epoch_summary.csv) uses actual epochs. The [proposed Paranal visits](results/cd_sum_visits.csv) and [14-system calendars](inputs/sum_dates.csv) are prospective. The calendar calculations use Astropy’s built-in ephemeris with network updates disabled. Times far beyond the available Earth-orientation and leap-second tables are approximate. Geometric visibility leaves instrument precision, scheduling and reference stars unresolved. The [synthetic signed sum](inputs/synthetic_sum.csv) contains fabricated measurements for software validation only.
