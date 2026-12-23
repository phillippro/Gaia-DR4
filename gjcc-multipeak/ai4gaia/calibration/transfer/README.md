# Which per-star calibration models erase orbital information?

This is a linear projection test with measured Gaia DR4 transit geometry, weights and observations. It measures the orbital signal a nuisance fit can absorb. It does not measure how much instrumental error any fit removes.

## Reproduce

Use Python 3.12.16, NumPy 2.3.5 and gaiamock 1.1.0. From this folder run

```sh
python transfer.py /path/to/GJCC06_benchmark.zip
```

The input is the observed gjcc06/v06/external/field/SB.json.gz member, with SHA-256 0ff70c180395f23b5321ddc82d517308e14b3352edeb9e9c0179e103b4effc8d. The companion injection results already in that archive are unused. The script overwrites power.csv and selection.csv in the working directory. The summary tables can be read without the parent archive.

## Experiment

- Exactly 6,244 sources with ≥30 usable transits over ≥1 year provide 504,312 transit averages from 12 regions. This step needs neither an astrophysical mass nor a valid FoV pair. The pair diagnostic uses one fewer star.
- Inject circular, dark-companion reflex orbits with 0.20 mas angular semimajor axes. Draw 16 isotropic orientations and uniform phases per star with seed 268134, reusing these draws at each of eight periods. There are 99,904 projections per period, 799,232 in total. Repeated draws per star are correlated. No new noise is generated.
- Whiten each measurement by its formal transit error times its saved OpenOrbit scale k. The five-parameter design X contains two positions, two proper motions and parallax. For whitened orbit s and whitened extra columns D, the reported percentage is 100 × ||(I−P[X,D])s||² / ||(I−P[X])s||², where P is the orthogonal projector. This is the retained squared signal-to-noise for a known waveform under independent Gaussian errors, conditional on the chosen model. Only five_parameter_over_raw uses ||s||² as the denominator.
- template_frozen uses the published OpenOrbit field template for stars with |Z| ≥ 4 before injection (250 stars). template_reselected recomputes Z on observations plus each injection. Use perspective-corrected observations where the requisite catalogue data exist. The exact linear score update is checked against direct gaiamock template_score calls on a subset. template_always fits a signed template amplitude for every star. This tests the [OpenOrbit Appendix C](https://arxiv.org/html/2612.30798v1#A3) template rule only.
- Three illustrative alternatives are fitted separately from the template. annual_fov_independent adds up to 12 offsets per star, one per FoV and one-year bin starting at J2014.75. These bins are a stress test, not instrument calibration intervals. annual_fov_signed imposes equal and opposite shifts for the two FoVs in each bin. annual_fov_group_centered additionally subtracts each column's inverse-variance weighted mean within every group of consecutive scans separated by gaps ≤0.3 d. This last model cannot learn common shifts and has little sensitivity to smooth orbital motion.
- power.csv reports retained power percentiles, mean retained power, and percentages of trials losing more than 10% and 25%. The observed_template subset refers to pre-injection selection. selection.csv counts actual template-decision changes. All trials in each row have equal weight.

## Interpretation

At one year the five-parameter fit alone retains a mean 67.37% of the raw squared signal. Relative to what remains, the reselected template retains 99.89% overall, or 97.29% among the 250 originally selected stars. Independent FoV-by-year offsets retain 43.65% on average and only 2.11% at the fifth percentile. Group-centred contrasts retain 99.999% on average by construction. None of these numbers establishes better calibration, orbital recovery or recovered mass. The test conditions on the selected model, omits changes in the fitted background at selection boundaries and does not run a period search. True errors may be correlated. A model learned entirely from other stars and fixed during inference has no direct target-fit projection cost, but may still bias results or remove common astrophysical modes.
