GD 133 / Gaia DR4 / 3810933247769901696
ESA/Gaia/DPAC. Data credit and licence CC BY-NC 3.0 IGO. Source row from Heidelberg Gaia DR4 TAP. Epoch file extracted for this source from
https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/EpochAstrometryGoldenSample/data/region=621/sector_001/EpochAstrometryGoldenSample_621_001_008.parquet
Prior archive retrieval 2026-12-07. Use the included files in the same directory.
Python dependencies numpy pandas scipy pyarrow matplotlib weasyprint
OPENBLAS_NUM_THREADS=4 python run.py > run.log
OPENBLAS_NUM_THREADS=2 python validate.py > validate.log
python plot.py
python summary.py
Graphics require Noto Sans CJK SC (adjust path in plot.py). Summary text refers to the supplied run, update manually if changing assumptions.
grid.csv: periods in years and eccentricities. M50 M90 M95 are detection completeness thresholds in Jupiter masses. M90_lo/hi are approximate Monte Carlo brackets, order statistics 903 and 941 of 1024. upper95 upper99 are pointwise conservative confidence bounds assuming negligible flux, fixed stellar mass and distance, NOT simultaneous coverage over periods. alpha columns are pre-conversion angular bounds. detect32 is estimated threshold-crossing fraction at 32 Jupiter masses. matchM90 and match32 are fractions of all simulated signals directly exceeding the global threshold with best period within 10 percent of truth, at M90 and 32 Jupiter masses. Signals are generated independently of the phase templates. Period and eccentricity grids include injection values, so off-grid recovery may be lower. Very high masses are formal conversions only.
null_cal.txt: 20000 null maxima. fullscan.csv: true-data score by template in mas squared. validate.log last two lines: Jupiter mass, number of direct trials, detections, correct periods. Seed 914. High mass test uses edge-on, low mass uses isotropic.
