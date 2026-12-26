# DR4 RVS availability

The 26 December 2026 audit used ESA Gaia DR4 TAP and DataLink. The queries are preserved in [retrieval.json](retrieval.json) with compact counts in [results.json](results.json). The two XML files use the Gaia data model with all available transits retained.

| Source | DR4 source ID | Mean spectrum | Epoch spectra | Flagged as contaminated |
| --- | --- | --- | ---: | ---: |
| ASASSN-15lh | 6408878249799922304 | No | 0 | — |
| SN 2017hcc | 2421760195100133632 | Yes | 7 | 1 |
| SN 2015da | 1496996424227576192 | Yes | 14 | 2 |

For ASASSN-15lh, the epoch and mean requests returned HTTP 200 with zero response bytes. These two empty responses are omitted. The source flags are both zero, the transit description query returned no rows, and the 2.5 arcsec search found only the original source. RVS provides no velocity measurement for this target. The exposure counts for the two Type IIn sources include all quality flags. These are archival spectra of the matched sources. Establishing a transient signal requires additional checks.

Data credit goes to ESA/Gaia/DPAC. See the [source flags](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_flags.html) and [RVS epoch data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html).
