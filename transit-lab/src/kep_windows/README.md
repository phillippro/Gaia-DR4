# Original Kepler long-cadence observing times

`windows.npz` has one NumPy float64 vector for each selected Kepler target. Access by unpadded KIC number as text, for example `np.load("windows.npz", allow_pickle=False)["3239945"]`. Times are in days on the BKJD scale (BJD_TDB minus 2454833), rounded to five decimal places. The maximum rounding error is 0.432 seconds. No fluxes are included.

These times describe the sampling of valid Kepler long-cadence observations in quarters Q0–Q17. Only finite TIME and finite PDCSAP_FLUX with SAP_QUALITY equal to zero were retained. An epoch in a predicted window indicates coverage. It says nothing about detectability without flux, noise and transit-shape tests. Missing samples cannot by themselves disprove a period. This dataset does not describe Gaia coverage.

- `manifest.csv` records the public product URL, FITS row count, retained count and time range per KIC and quarter. `ok` means a product passed the header and time checks. `no_file` means the standard product key returned NoSuchKey from the STScI S3 bucket. `unavailable` would indicate an unresolved retrieval or validation error.
- `coverage.csv` gives the sample count in the nominal duration centered on each input event and distance in minutes to the nearest retained cadence. For this sanity check the same catalogue duration is applied to both epochs.
- `kics.txt` fixes the target selection. The original filter selected Kepler signals classified as duo, excluding the veto pool.
- `kepler_windows.py` requires requests, astropy and numpy. Run `python kepler_windows.py` to redownload the fixed list. To regenerate the selection, use `python kepler_windows.py --signals /path/to/signals.csv`. These commands replace the local archive and manifest.
- Run `python verify_windows.py /path/to/signals.csv` to check the archive against the catalog and rebuild the event coverage table. This step uses NumPy.

Source products are from [MAST Kepler](https://archive.stsci.edu/missions-and-data/kepler) via STScI public S3. See the [Kepler archive manual](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/MAST_Kepler_Archive_Manual_2020.pdf) for FITS conventions. Each successful retrieval verifies KEPLERID, QUARTER, TIMESYS and the BJD reference in the FITS headers.
