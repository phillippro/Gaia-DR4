GD 133 = WD 1116+026 = Gaia DR4 3810933247769901696. Retrieved 2026-12-07.
The source and flags rows come from the Heidelberg Gaia DR4 TAP service. The two Parquet files contain all matching rows and original columns from ESA's bulk release for this source. The photometry CSV is a subset of those columns. Source and transit IDs are 64-bit integers. Import IDs as strings in spreadsheet software to preserve every digit.
Astrometry parent file
https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/EpochAstrometryGoldenSample/data/region=621/sector_001/EpochAstrometryGoldenSample_621_001_008.parquet
Photometry parent file
https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=621/sector_001/EpochPhotometry_621_001_011.parquet
Data model and units
https://gea.esac.esa.int/archive/documentation/GDR4/
Epoch processing: include used_by_agis_al CCDs. Add centroid_pos_error_al and agis_source_excess_noise in quadrature. Use barycentric observation time relative to J2017.5, scan position angles, along-scan parallax factors, and an along-scan colour factor. Fit two tangent-plane coordinates, two proper motions, parallax, and a colour coefficient. Acceleration fit adds a constant second derivative for each tangent-plane coordinate. Quoted acceleration errors use a transit-clustered sandwich covariance with a finite-sample correction.
Circular-orbit scan: 480 equally spaced frequencies, periods 0.3 to 6 years. At each frequency fit four projected sine/cosine terms jointly with the six nuisance coefficients. The scan statistic is the improvement in weighted chi-square relative to the six-parameter model. Global false-alarm probability estimated over the same frequency grid using 4,000 null residual sign randomizations, one random sign per field-of-view transit shared across all its CCDs. No injection-recovery or eccentric-orbit search.
Data credit: ESA/Gaia/DPAC. Gaia data licence: CC BY-NC 3.0 IGO.
