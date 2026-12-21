from pathlib import Path
src=Path('make.py').read_text()
base=src[:src.index('start(1,')].replace('/ 06','/ 13')
sub=src[src.index('start(2,'):]
for j in range(6,1,-1):sub=sub.replace(f'start({j},',f'start({j+7},').replace(f'end({j})',f'end({j+7})')
sub=sub.replace('page 2','page 9').replace('Suggested first six weeks','Next phase of the survey').replace('Weeks 1–2: deliver the host ledger and data-access audit. Weeks 3–4: complete pilot vetting and freeze the cuts. Weeks 5–6: release recovery maps, candidate dossiers and ranked observing windows. Expand only after measuring the false-alarm workload.','First calibrate detector flags with comparison stars. Test the frozen cuts on new white dwarfs, inject simulated transits and measure the follow-up cost before scaling to the full catalogue.').replace('y+=14','y+=12').replace('enumerate(refs)','enumerate(refs+[("O’Brien et al. (2024) · 40 pc table A1","https://cygnus.astro.warwick.ac.uk/phrtxn/"),("TEPCat · WD 1856+534 ephemeris","https://www.astro.keele.ac.uk/jkt/tepcat/planets/WD_1856+534.html"),("ESA · Epoch photometry and acquisition flags","https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html")])')
s=base+'\n'+''.join(Path(f).read_text()+'\n' for f in ['lead','intro','figures','audit','case','summarypage','follow'])+sub
s=s.replace('page 5 describe','the DR4 paper describe').replace('See page 10','See page 13').replace('Closest agreement in position and magnitude required','Position and magnitude cuts applied').replace('in the DR4 paper describe','in the DR4 paper describe')
Path('render.py').write_text(s)
