# Observation provenance

Retrieved 2026-12-30 via [ESA Gaia Archive](https://gea.esac.esa.int/archive/). The target and all comparison stars are from Gaia DR4.

- `source.raw` is the target EPOCH_ASTROMETRY CSV. Its complete DataLink URL is in `source.url`.
- `query.adql` was submitted to `https://gea.esac.esa.int/tap-server/tap/async` with LANG=ADQL, FORMAT=csv, REQUEST=doQuery, PHASE=RUN. The response is frozen in [matches.raw](matches.raw). Use the [saved query](query.adql) for a new extraction.
- The 60 IDs in `selected.csv` were ranked solely by colour, G and distance before retrieving epoch residuals. Group 0 includes the 13 closest photometric matches within the ranking. Groups 1 to 3 are the remaining 47. Exact requests appear in group*.url. Only complete, CRC-verified packets with all requested source IDs enter the analysis.
- The earlier [orbit and observation files](../../nbody/) supply the original Gaia observations, MAST TESS and SDSS APOGEE DR17 data products. The field analysis reuses the Newtonian model, seeds, compressed observations, templates and local residual designs. The target is Gaia DR4 1310908754150989824, TIC 458517791, 2MASS J16375183+2831560.

Credit ESA/Gaia/DPAC. This work has made use of data from the European Space Agency (ESA) mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement. See the [Gaia users page](https://www.cosmos.esa.int/web/gaia-users) for data use and release citation guidance. Other original survey acknowledgements and methods are preserved in the [alias analysis](../../nbody/alias/README.md).
