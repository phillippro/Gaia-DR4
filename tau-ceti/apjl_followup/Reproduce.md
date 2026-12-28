# Reproducing the annual-orbit study

All commands below run from `tau-ceti/apjl_followup`. Keep the sibling folders `independent_validation` and `orbit_geometry` in place for the full analysis. In the local replay archive only the required files from those projects are included. The study writes generated results under `out/`, `figures/`, `tables/`, `magnitude_extension/data/` and `tmp/`. The split query for G = 6–9 also produces a derived `magnitude_extension/raw/group_6.csv`. A replay also replaces the generated HTML and PDFs. Use a working copy for recomputation.

## Checking the revision

**Current Letter and reference samples.** The [new magnitude analysis](across_G/README.md) has a separate replay, including the six-page evidence note. Run `python3 across_G/check_summary.py` for the quick audit. The [instrument study](mechanism/README.md) has an independent check using its reduced tables. The steps below cover the earlier studies, the 49-page evidence supplement and the Letter at this path.

**What a Git checkout contains.** The offline table checks, manuscript sources and reduced products are included. The large historical data downloads, private software and journal originals are excluded. Instructions about the full archive refer to the separate offline input snapshot. Read the ledger and check data availability before attempting a raw-data rebuild.

With Python and NumPy, these checks of the τ Ceti example run offline.

```sh
python3 orbit_check.py --label "Tau Ceti"
python3 example.py
```

The first reports a parallax loss of 0.4255 for the 385.2-day orbit. The second starts with 522 CCD measurements and tests the fit across 30 withheld groups. With the dependencies below, `python3 verify.py --pdf` also checks the results and the two documents. Before recomputation use `shasum -a 256 -c results.sha256` on macOS or `sha256sum -c results.sha256` on Linux for the reduced outputs. The archive root has its own manifest for the full distribution.

The full offline archive supplies the 80 dependencies in [inherited.sha256](inherited.sha256) in their original relative locations. The core manifest and extension manifest describe separate sets of snapshots. Run `python3 archive_inputs.py` and `python3 magnitude_extension/inputs.py` for the two inventories. Either accepts an optional `--get` to retrieve missing public responses. Keep the offline copies for repeatability, since upstream formatting, data and availability can change.

## Short paths

| Goal | Command | What is needed |
|---|---|---|
| Measure the sign and parallax loss | `python3 orbit_check.py --label "Tau Ceti"` | NumPy and the reduced scan and orbit tables |
| Test the same calculation on one published OA star | `python3 orbit_check.py --source 856096765753549056` | NumPy and `out/oa_elements.tsv`, `out/scans.tsv` |
| Repeat the 30 group deletions for τ Ceti | `python3 example.py` | NumPy, three small tables and the original calibration helper |
| Check the additional tests | `python3 magnitude_extension/verify_extension.py` | NumPy, SciPy, pandas, PyERFA, reduced tables and the query manifest |
| Audit the numerical results | `python3 verify.py` | Scientific Python environment and reduced tables |
| Also verify the PDF structure | `python3 verify.py --pdf` | Add PyMuPDF and both PDFs |
| Exercise browser calculations without a browser | `node check_inspector.js` | Node.js with Blob and VM support, HTML, OA and magnitude-test tables |
| Rebuild the displays | `python3 reproduce.py render` | Reduced tables, Python plotting stack and `inspector.template` |
| Typeset both documents | `python3 reproduce.py paper` | Figures, tables, TeX Live, AASTeX 7.0.2 |
| Build small, independently usable archives | `python3 export_letter.py`, `python3 export_evidence.py` and `python3 export_example.py` | Results appear in `tmp/` |

The new Figure 2 comes from `across_G/charts.py`. The core render stage leaves this figure in place. If you rerender the extension, synchronize `across_G/paper/figures/range.pdf` and the corresponding Letter source with this folder before compiling.

The portable example ZIP includes its own `README.txt`, a 59-visit table, the 522 selected CCD measurements and design columns, and the 58-star calibration. Its default test only needs NumPy. The editable Letter ZIP contains a single TeX source with the numerical table and bibliography in line, four vector figures and the unmodified AAS class. Run pdfLaTeX three times in the extracted source folder. No external bibliography tool is required. The editable supplement ZIP uses a standard article class. Its build script records the files used by TeX and checks an isolated compilation against the supplied rendering on every page.

## Environment

We used CPython 3.9.0, NumPy 1.24.4, SciPy 1.8.0, pandas 2.3.3, PyERFA 2.0.1.5, Matplotlib 3.5.1, Pillow 9.2.0 and PyMuPDF 1.26.4 on macOS. See [requirements.txt](requirements.txt). These are the tested versions. The older SciPy and Matplotlib wheels may require the same Python generation. The browser test used Node.js 23.11.0. The PDFs used pdfLaTeX from TeX Live 2018 with the [official AASTeX 7.0.2 archive](https://journals.aas.org/wp-content/uploads/2026/06/aastex702.zip).

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 reproduce.py --list
python3 verify.py --pdf
```

The orchestrator selects one thread for common numerical libraries, a noninteractive plotting backend and a project-local cache. It resets inherited project paths. Assertions are part of the checks. Run without Python's optimization switch. Floating point fits near rank loss can depend on the numerical library. Compare results numerically across platforms. A PDF timestamp can change even for identical typesetting.

## Full replay

Check the inputs with `python3 archive_inputs.py`. The offline kit should report 248 matches, made up of 110 ordinary public responses, 45 field packets, 13 extracted Hipparcos records and 80 inherited project inputs. This check is read-only. The [extension](magnitude_extension/README.md) adds 118 snapshots, comprising 30 query responses and 88 epoch packets. The analysis distribution also includes the official unmodified TeX archive in `vendor/`. The extracted records make the large parent Hipparcos distribution unnecessary.

```sh
python3 archive_inputs.py
python3 magnitude_extension/inputs.py
python3 reproduce.py all
python3 verify.py --pdf
python3 example.py
node check_inspector.js
```

The default `python3 reproduce.py` runs numerical checks only. `all` starts at the census. It retains the digitized literature series and optional ExoFit outputs as pinned numerical inputs. `everything` adds the literature extraction stage, which requires the three original files described below. Neither mode requires or automatically executes a private package. The steps have no routine network dependence. The nonlinear orbit search and paired simulations can take substantial time. The first plot in a fresh analysis directory can pause for several minutes while Matplotlib indexes system fonts. Per-script logs are in `tmp/log/replay_*.log`. To resume an interrupted replay at a named script, for example, use `python3 reproduce.py all --start rephase`.

### Stage order

| Stage | Work |
|---|---|
| `extract` | Recover the Hekker and Galland dates and velocities. The Hekker audit also uses a second rendering of the same figure. |
| `census` | Inventory the four period-bearing table families, build window and field rosters, reconcile identifiers and write epoch requests. |
| `ground` | Prepare nightly velocities, test physical amplitudes and phase coverage and compare reductions. |
| `sky` | Reduce observations, refit the external calibration when a training star is tested, project orbits, audit clipping and covariance, compute offsets and annual harmonics. |
| `space` | Parse Hipparcos and Gaia velocity epochs, then cross-check sky geometry and velocity selections. |
| `joint` | Test the physical optimizer, fit dated data, vary ephemerides and nuisance terms, search the annual interval, test later ESPRESSO nights and [randomize the joint residuals](Joint_null.md). |
| `power` | Form the validation sample, simulate nulls and injections, set matched thresholds and quantify orientation dependence. |
| `field` | Analyze the additional field sample, compare independent time and field subsets, check the portable correction and export the τ Ceti CCD example, and run the magnitude-only and β Herculis checks. |
| `extension` | Audit the additional inputs, repeat the sky, actual-scan and field analyses, check the phase bound and verify the new results. |
| `render` | Write figures, LaTeX rows, individual fit pages, the 147-row table and the standalone HTML. |
| `paper` and `check` | Compile, then check the numerical results. Use `verify.py --pdf` for document-level checks. |

A cold reconstruction must retain `out/hip1_requests.json`, `out/image_requests.json`, `out/rvbank_requests.json` and `out/rvs_retry.json`, which describe the captured transactions. Retain the three `out/exofit_*.tsv` files unless running ExoFit separately. For the ordinary offline replay also retain `out/lick_fig1.tsv`, `out/digitization.tsv`, `out/elodie_fit.tsv`, `out/figure_audit.tsv` and `out/elodie.tsv`. Keep the source plans, checksum records, manuscript, template and sibling inputs. The public response bytes are organized by the local file names in [sources.json](sources.json). Both `raw/` caches are excluded from Git. The extension uses [its own manifest](magnitude_extension/sources.json). The sky and scan analyses preserve the selection history in the accompanying design notes.

## Public inputs and provenance

[queries.adql](queries.adql) contains separate query blocks. [sources.json](sources.json) records source URLs, request details, sizes where available and SHA-256 digests. [inherited.sha256](inherited.sha256) identifies the exact project files used. The local design records in `*plan.md` and `Plan.md` document what was already known at each step. Their checksums are local consistency checks, with no external timestamp or preregistration.

* The first transfer of the main Orbital subset ended early. The archive includes an overlapping tail and a separate source-ID and period query. The union has exactly 453,184 distinct IDs and agrees with that independent query on each period. `population.read_main` also accepts a complete first transfer.
* For Gaia, `all_source_astrometry` supplies the CCD count used in the source comparison. The ordinary source table differs for 38 objects. Counts and epoch selection are in [source_audit.tsv](out/source_audit.tsv). The epoch reduction is a reconstruction using public observations. It does not assume identical internal processing.
* Selected empty Gaia velocity replies are recorded explicitly. A missing or rejected velocity has no likelihood term. The measured data are retrieved from the archive endpoints in the manifest. Tables of simulated trials and projections are identified separately in [Tables.md](Tables.md).
* To obtain missing public responses in a separate checkout use `python3 archive_inputs.py --get`. If extracted Hipparcos records are absent, this can fetch a large parent ZIP. Extraction only reads the listed members. Existing files are preserved. `--live` permits changed bytes in the two public data groups only. Transport order, wrappers and revised archives can change the bytes. Record the changes and recheck all numerical results before treating such a replay as comparable. Sibling files are checked locally.
* To repeat the literature extraction retrieve the pinned originals with `python3 archive_inputs.py article --get`. Then run `python3 reproduce.py extract` before the census. The upstream papers are [Hekker et al.](https://arxiv.org/abs/astro-ph/0604502) and [Galland et al.](https://arxiv.org/abs/astro-ph/0509112). Digitized epochs and amplitudes are approximate. Original journal PDFs and source archives are omitted from the kit.
* The current typesetting code verifies the bundled AASTeX class. For a separate copy of the official ZIP use `python3 archive_inputs.py tex --get` or an installed class for the PDF build. The standalone source export uses the official ZIP.

### Literature inputs recorded in code

For β Herculis, [Gray (2016), Section 3 and Table 2](https://doi.org/10.3847/0004-637X/832/1/68) supplies the 411.04-day spectroscopic period, eccentricity and periastron date in `beta_her.py`. The control uses only the published timing and compares the resulting sky fit with the reported K and argument of periastron. No individual velocities were extracted for this star. Its Gaia CCDs were already part of the 226-source sample. The timing in days is taken directly from the text to avoid a rounding difference when converting years.

## Optional ExoFit check

The retained residuals, predictions and ellipses are sufficient to plot and verify the five K26 systems. The optional calculation uses the local project adapters in `../independent_validation/optional/`. Set `EXOFIT_ZIP` to a trusted local copy of the original archive if it is outside `~/Desktop/ExoFit.zip`. The adapter verifies SHA-256 `854e662db9980a24866b088b4d46e1d8f49315ea444a0591ee418af5cba57fc7`. The archive and its source code are excluded.

After `sky`, run `python3 exofit5.py` in a compatible installation. Then run `python3 reproduce.py render paper check`. Each fit fixes a period, fits four sky coefficients and five ordinary astrometric terms, and repeats time-group deletions. The three-dimensional joint fit uses a separate implementation. Agreement between codes on shared inputs cannot establish a companion.
