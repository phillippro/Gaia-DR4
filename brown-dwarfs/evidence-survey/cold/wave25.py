"""Re-use the same detrending windows and wavelength calibration audit
for GJ 618.1 and EPIC 211432321. One primary CCF per HARPS spectrum.
"""
from pathlib import Path
import wave14,indices14,sys
from select_list import P
def main(root,acts):
    folder=P/'spectra25'
    folder.mkdir(exist_ok=True)
    wave14.OUT=folder
    if 'manifest'in acts:wave14.manifest(root,['w25','w32'],52)
    if 'full'in acts or 'partial'in acts:
        wave14.run(root,'partial'in acts,52,52)
        indices14.F=folder
        indices14.run('full'in acts)
if __name__=='__main__':main(Path(sys.argv[1]),sys.argv[2:])

