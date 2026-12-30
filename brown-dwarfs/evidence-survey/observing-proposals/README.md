# Observing proposals for two exosatellite candidates

Prepared 30 December 2026. The files are editable investigator drafts. No observations have been approved, no blocks have been uploaded and no proposal has been submitted. The programmes use ESO equipment because both targets have relevant VLT observations and the candidate-specific tests require the same facility to control systematics.

## Read first

[The six-page guide](output/pdf/guide.pdf) compares the three requests, lists example visits and gives a pre-submission checklist. Use it for planning and keep it separate from the science attachments. Each science attachment stands alone.

| Priority | Science attachment | Editable source | Form text | Time |
|---|---|---|---|---|
| 1 | [CD−35 2722 B](output/pdf/cd.pdf) | [cd.tex](science/cd.tex) | [CRIRES+ fields](forms/01_CD-35_2722_B.md) | 8 h |
| 2 | [HD 206893 pilot](output/pdf/pilot.pdf) | [pilot.tex](science/pilot.tex) | [Pilot fields](forms/02_HD_206893_pilot.md) | 4 h |
| 3 | [HD 206893 monitoring](output/pdf/monitor.pdf) | [monitor.tex](science/monitor.tex) | [Monitoring fields](forms/03_HD_206893_monitoring.md) | 12 h |

**Best independent test.** Schedule CD−35 2722 B near the February 2028 velocity minimum and the spring recovery. A resolved K-band velocity series probes the moving body directly. Common motion in two bands is necessary evidence for orbital motion. It does not prove that the motion cannot be atmospheric. Recovery at the specified phase depends on precision, amplitude, timing and the noise model.

**Earliest opportunity.** A four-night pilot in 2027 measures the orbit of c and the differential velocity of B and c. It is useful without the extension. ESO expects to announce the [first Period 118 Fast Track call](https://www.hq.eso.org/sci/publications/announcements/sciann17816.html) in February 2027, covering May through August. Whether the desired UT slots will be offered remains unknown. No subsequently expected call or instrument availability is represented as confirmed. If a programme moves, regenerate the windows and figures and revise the prose. The 2027 autumn and 2028–29 season options in [the CD visit list](results/cd_visits.csv) are alternatives to the same eight visits.

**Extension.** Reassess the HD 206893 monitoring request after validating the measurement floor. In the conservative case the edge-on 0.4 Jupiter-mass signal is usually missed by the two-season experiment. The historical fits remain consistent with the known system. The presence of a strong preference for B over a forced orbit on A does not imply a satellite. Fit A, B, both and neither. Do not count these two deliberately selected candidates as an unbiased occurrence-rate sample.

## Working files

- The three `science/*.tex` files retain the official December 2026 ESO preamble, headings and format. Compile each beside its corresponding vector figure, using `pdflatex cd.tex` or the matching filename. Put the single two-page PDF into the corresponding [p1 application](https://www.eso.org/p1). The internal planning guide, forms and code stay separate.
- [CD target list](forms/CD_targets.csv), [guide positions](results/cd_pointing.csv) and [CRIRES+ templates](forms/CD_sequence.csv). A is the AO guide. B is the science and slit-viewing target. A 0.4 arcsec jitter box is a provisional choice for a 6 arcsec throw. Use a fresh propagated guide position for each execution. Do not apply proper motion twice. For the example B position, a local linear relative motion is added to the motion of A. Confirm the resolved source in a current image.
- [HD target](forms/HD_target.csv), [sky and fibre coordinates](results/hd_visits.csv), [sequence worksheet](forms/HD_sequence.csv) and [timing](results/hd_visit_timing.csv). A is the fixed fringe tracker. Use `short` for the pilot and `paired` for the later seasons. The already projected east component includes cos(dec). The science acquisition position is the aimed position for c. Each subsequent science template starts there. In a template the first relative offset moves to A, B or c. Remaining offsets are zero. Sky motion is the separate internal sky offset and must be checked against a field image. The three host reference observations are handled with the same offset convention. The stored rows for S describe the acquisition-relative aim, before taking that internal sky offset. Numbers are examples for p2 entry, never executable instructions or certified OBs.
- [Exposure costs](results/time.csv), [ETC order and detector estimates](results/etc.csv), [velocity-information calculation](results/rv_information.csv) and [per-coordinate astrometric scaling](results/hd_duration.csv). The times in scheduling tables are UTC midpoints. p2 absolute timing intervals refer to starts. The exposure-by-exposure clock uses nominal costs and margins only. Current controls, weather, Earth orientation and an instrument-specific observability tool must be checked before any real observation.
- [Methods and sources](METHODS.md) record datasets, equations and assumptions. [Download provenance](input/public_sources.csv) contains the exact public query URLs. The two original parent analyses and their manuscripts were left unchanged.

## Offline reproduction

To regenerate the tables and PDFs from the frozen inputs, use a scratch copy of this directory and run the following command from the directory containing this README.

```sh
bash design/replay.sh
```

This needs Python with the packages in [the working environment list](requirements.txt), a LaTeX installation with pdflatex and Helvetica support, and the included inputs. No online access, service credentials, scheduler or cluster is required. The script uses one numerical thread. It reuses [the geometry screen](results/windows.csv). To recompute the geometry with the locally installed astropy and its bundled Earth-orientation data, run `bash design/replay.sh --new-geometry`. Timing differences at the grid boundary are possible with updated astronomy packages. The forecast is frozen to the design dates and some prose contains rounded values. Update hard-coded captions and claims if a design assumption changes.

`design/extract.py` is optional and regenerates the survey extracts when the parent survey is present. `design/ingest.py` is optional and only for rebuilding the archived inputs from raw service files. The default replay needs neither the original checkout nor the large service files. The scripts validate the one-orbit waveform including its published constant, Monte Carlo recovery, sky positions, fibre offsets, exposure budgets, and PDF structure. To audit the PDFs without rebuilding, use `python3 design/audit_pdf.py`. To verify the distributed files before rebuilding run `shasum -a 256 -c SHA256SUMS` inside the unpacked directory.

## Limits on readiness

The schedules give illustrative dates based on sky geometry. The next live call and instrument package govern actual availability. Final p2 execution-time and syntax validation, identification of any protected targets, up-to-date ephemerides and investigator-only disclosures remain outstanding. No background experience, funding, previous awards, consensus of collaborators or access to future proprietary data is assumed. Follow the actual call's authorship, AI disclosure and anonymity requirements.
