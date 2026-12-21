# Pi Mensae b, Gaia DR4 pilot
Run from this directory with Python 3.12, numpy, scipy, astropy, matplotlib and reportlab. No network needed.
    export OPENBLAS_NUM_THREADS=1
    python run.py > results
    python checks.py > checks.txt
    python plot.py
    python note.py
The PDF and plot use manually transcribed summary numbers. Update them after changing inputs.
Raw files are unchanged downloads. Space-separated columns or CSV arrays are parsed in fit.py.
- gcsv, ESA Gaia DR4 epoch astrometry, https://gea.esac.esa.int/data-server/data?ID=Gaia%20DR4%204623036865373793408&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_STANDARD&RELEASE=Gaia%20DR4
- hipiad, ESA HIP 26394 IAD https://hipparcos-tools.cosmos.esa.int/cgi-bin/HIPcatalogueSearch.pl?hipiId=26394
- butler, Butler et al. 2006 UCLES https://exoplanetarchive.ipac.caltech.edu/data/ExoData/0026/0026394/data/UID_0026394_RVC_001.tbl
- h1, Hatzes et al. 2022 HARPS Table 3 https://content.cld.iop.org/journals/1538-3881/163/5/223/revision1/ajac5dcbt3_mrt.txt
- vdam, Damasso et al. 2020 Tables B1 and B2 https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2bA/642/A31&-out.max=5000

This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.
Please cite the underlying papers, NASA Exoplanet Archive and CDS VizieR when using the data.

Parameter order in results: P days, e, stellar omega degrees, Tperi minus 2458388 days, K m/s, i degrees, node degrees. beta: east/north offsets mas at 2017.5, parallax mas, east/north motion mas/yr, chromatic coefficient. RV groups 0..6 are UCLES, HARPS, ESPRESSO pre/post and CORALIE 98/07/14. Fixed floor values in m/s are 5,1.6,1.5,1.5,6,6,6. checks.py independently iterates maximum likelihood floors. AAT times as provided. Secular RV trend assumed +0.106 m/s/year. Hip epochs inferred from abscissa partials. First-order linearised perspective propagation and local tangent planes. Gaia CCD errors propagated as independent within each mean with a common transit floor added afterwards. tests.csv gives local profile comparisons conditional on the model. Half-year blocks start at first accepted Gaia visit. RV nuisance terms are phenomenological, not orbital solutions for c and d. No inference on their existence. Fit does not model full calibration covariance, stellar activity, frame spin, light time across orbit, or non-Keplerian interactions.
