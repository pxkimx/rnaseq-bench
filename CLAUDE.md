# RNAseq Bench — notes for Claude Code

Local app for bulk + single-cell RNA-seq analysis (FastAPI + Scanpy/PyDESeq2, vanilla-JS UI, in-app Claude assistant).
Owner: Paul (biologist, learning the analyses — explain the *why* in plain language in every figure's "how"/"yours" text).

## Layout
- `server/app.py` HTTP API · `server/sc_pipeline.py` single-cell · `server/bulk_pipeline.py` bulk · `server/pseudobulk.py`
  sample-level tests · `server/sc_extra.py` / `server/bulk_extra.py` expert add-ons (v3.2) · `server/resources.py`
  cached downloads (gene sets, PROGENy, CollecTRI, CellTypist models) · `server/io_utils.py` readers · `server/geo.py`
  GEO + Ensembl · `server/agent.py` assistant tools · `server/codegen.py` reproducible script · `server/report.py` PDF ·
  `server/dossier.py` gene dossier (Biopython Entrez/UniProt/KEGG/alphafold_db; `/api/dossier/{gene}`, agent tool
  `gene_dossier`, UI `openDossier()`) · `server/selftest.py` · `web/index.html` the whole UI (single file) · `launch.sh` Mac launcher · `tests/` harness.
- Job output: `TL_HOME/jobs/<id>/` (result.json drives the UI; figures/*.png; CSVs). `TL_HOME` = ~/Library/Application Support/RNAseqBench.
- Every figure goes through `job.figure(id, title, fig, how=, yours=)`; sections via `job.section`. Keep that contract —
  the UI, PDF report and agent all read result.json.

## webapp/ — the browser-only version
`source/webapp/` is a separate, static app (index.html + app.js + pipeline.py) that runs QC → HVG → PCA →
neighbours → Leiden → markers inside a browser tab via Pyodide. It shares no code with `server/` on purpose:
scanpy, anndata, PyDESeq2 and harmonypy cannot run in WebAssembly (numcodecs, google-crc32c, numba, torch
have no wasm wheels — verified, not assumed), so it calls sklearn/igraph directly and does UMAP in JS.
Never add an approximation of DESeq2, Harmony or CellTypist there; those steps are absent by design and the
page says so. Deploys to Cloudflare Pages as static assets.

## Run / build / test
- `./dev.sh` — server from source with auto-reload (uses the app's venv). `./build_mac.sh` — refresh `../RNAseq Bench.app` in place + zip.
- `python -m server.selftest` — 2-minute simulated sc + bulk run. `tests/README.md` — synthetic GEO-style datasets and `tests/run_job.py`.
- Offline resources for tests: `RB_RESOURCE_DIR=tests/res_offline` (make with `tests/make_resources.py`).
- Bump `VERSION` + `CHANGELOG.md` for every change that ships; the launcher uses VERSION to replace a running older server.

## Conventions / gotchas
- No `np.cross` on 2-D vectors (NumPy 2.5 errors). pandas 3 is in use (string dtype). Python 3.10–3.13; 3.14 unsupported (harmonypy, scanpy).
- Anything needing internet (GEO, Enrichr, gene sets, PROGENy, CellTypist) must degrade to an `[info]` flag, never fail the run.
  That rule covers the generated script too — its optional steps run under `step()` in `codegen.py`.
- TLS: `server/__init__.py` points SSL_CERT_FILE/REQUESTS_CA_BUNDLE at certifi. The Mac app's python.org build
  has no CA bundle, so without it every `urllib` download (decoupler/omnipath, UCSC) fails with
  CERTIFICATE_VERIFY_FAILED while `requests`-based ones (GSEApy) work — a confusing half-offline state.
- GEO metadata is free text and one series matrix per platform: read them all (`io_utils.read_series_matrices`),
  clean level capitalisation and units (`unify_level_case`, `numeric_with_units`) before deciding what is
  continuous. Gene IDs may be Ensembl **or RefSeq** (`map_gene_ids`); unmapped IDs make every gene-set step
  silently find nothing.
- Never report an arbitrary grouping as a result: `infer_groups` returns how it guessed, and the A/B fallback
  is refused rather than analysed.
- Non-fatal errors: wrap in try/except and call `log_exc("where")` so the traceback lands in the server log.
- DESeq2: reference level must be first in the Categorical (else lfc_shrink silently does nothing).
- Cells are not replicates: single-cell DE between conditions is pseudobulk per sample.
- Gene dossier: every source runs under `guarded` + a 25 s `DEADLINE` (Entrez and alphafold_db open URLs with no
  timeout; Entrez retries 3× 15 s by default — set to 2× 2 s). Only complete dossiers are cached
  (`~/.rnaseq-bench/dossier/`). KEGG gene ids for hsa/mmu/rno are NCBI Gene ids (Biopython's `kegg_conv`
  rejects `ncbi-geneid` sources). `python tests/test_dossier.py` checks the offline/hung paths without network.
- Sister apps: MassSpec Bench :8766, Structure Bench :8767 (dossier links to `#uniprot=` / `#gene=&species=`),
  Clone Bench :8768.
- Nothing writes inside the app bundle. `launch.sh` cd's to the app folder, so any library that defaults
  to a relative path (Scanpy's `sc.settings.datasetdir` is `./data`) lands inside `RNAseq Bench.app`, where
  the write may also be refused. `demo.py` sets `datasetdir` to `TL_HOME/examples`; `examples/` shipped with
  the app is read-only. Keep a download and its caching separate — a failed cache write must not discard the
  data (it used to fall back to simulated PBMCs while online).
- Job-path guards compare paths (`Path.is_relative_to`), never `str.startswith`: job `ab12` must not reach
  `ab12cd`. `server/app.py` (files, gene) and `server/agent.py` (`_job_dir`, write paths).
- Theme (3.10.0): tokens on `:root`, overridden by `:root[data-theme="light"|"dark"]`; the media query is
  written `:root:not([data-theme=…])` so an explicit choice wins. An inline script in `<head>` applies the
  saved choice **before first paint** — do not move it to the end of the page, that was the flash. The
  `Light | Dark` pill lives in `.themewrap`, which the narrow-width rules must keep visible (the old moon
  button was inside `.foot`, which is hidden under 900px, i.e. inside Toolbox Launcher's frame). Switching
  dispatches `themechange` for the canvases; CSS follows by itself. Figures stay print-coloured on a white
  mat (`.fig{background:#fff}`) in both themes.
- Measuring contrast in the browser pane: kill transitions first (`*{transition:none!important}`). With the
  pane hidden, frames are throttled and a transitioned colour freezes part-way, and `getComputedStyle` hands
  back that half-finished value as if it were final — it reported light-theme colours in dark and vice versa.
- Quitting kills every process *below* the server (`lifecycle.descendants`, read from `ps`), not only the
  ones passed to `register_child`: PyDESeq2's `DefaultInference(n_cpus=4)` makes joblib fork a loky pool
  the server never gets a handle to, and `os._exit` skips joblib's own atexit. `run_safely` also calls
  `lifecycle.stop_pool()` so the pool does not idle for 300 s between analyses.
- Job files other processes read while an analysis runs (`status.json`, `result.json`, `request.json`) go
  through `common.write_json`, which writes a neighbour and `os.replace`s it. A plain `write_text`
  truncates first and was caught half written on 7% of reads under load (`tests/test_job_files.py`, which
  keeps a control case so a plain write cannot creep back in).
- Gene-symbol case, two opposite rules (3.9.1, `resources.match_case`): **decoupler networks** (PROGENy,
  CollecTRI) use each organism's own spelling — mouse `Tmprss2` — so translate the data into the network's
  case; never upper-case mouse for these. **Enrichr gene-set libraries** are upper-case for every organism,
  `KEGG_2019_Mouse` included, so GSEA/Enrichr *do* upper-case mouse symbols, correctly. Getting this
  backwards cost the whole TF section in bulk and, in single cell, silently scored 1–2 of 14 pathways and
  showed them as the result — hence `resources.coverage` and the flag when under half can be scored.
  `tests/test_activity_case.py` covers both directions and the sparse case.
- Tests must not run against the user's own `TL_HOME`: writing into a job folder changes its date and moves
  that analysis to the top of Recent. `tests/fake_agent_test.py` hard-links a job into a temp home instead.
- Mac app runs `launch.sh` (arm64 re-exec guard, venv rebuild guard, requirements hash → reinstall). In gui
  mode the launcher **waits on the server** so the app is a real Dock entry; do not put it back in the
  background.
- Quitting (`server/lifecycle.py`, `tests/test_lifecycle.py`): closing the window stops the app. The page
  holds `GET /api/window` (SSE) and posts `/api/alive` every 3 s; the dropped connection is the signal that
  counts — the browser pane closes tabs without firing `pagehide`, so the `sendBeacon` on `/api/closing` is
  a fallback, not the mechanism. Six seconds with nobody connected after a drop → quit; three minutes with
  nobody connected at all → quit; launcher pid (`RB_LAUNCHER_PID`) gone → quit. `RB_NO_AUTOQUIT=1` (dev.sh)
  turns it off. Two traps for anyone touching this: a page's heartbeat must be dropped with its channel
  (`window_closed`), or the next check clears the "closing" flag and the six seconds become three minutes;
  and find a server with `lsof -nP -iTCP:$PORT -sTCP:LISTEN -t`, never `lsof -ti tcp:$PORT`, which also
  matches the browser's own end of the connection — the app would refuse to start, or kill the browser.

## v3.2 status (shipped 3.2.0; 3.2.1 is the real-data / packaged-app fix round)
Shipped and tested on the synthetic datasets in `tests/`: bulk GSEA prerank, PROGENy/CollecTRI activity
(contrast + per-sample), genes-of-interest, covariate-adjusted PCA; sc feature plots, UMAP split by condition,
alluvials, PROGENy per population, PAGA + DPT, LIANA, silhouette per resolution, sub-clustering
(`subset`, `subset_key`, `subset_from_job`), GSEA on pseudobulk. CellTypist is wired but its model needs
internet, so it is still untested here.

**Parameters section** (`server/params_spec.py`): each pipeline ends its run by writing
`result["params_panel"]` — groups of fields, each with `key`, `label`, `value`, `why`, `source`
(auto / user / default / data) and a control `type`. `web/index.html` renders it generically as the
"Parameters" report section, and `_panel()` in `sc_pipeline.py` / `bulk_pipeline.py` builds it.
Rules when you add a parameter:
- Every editable field's `key` must be a parameter the pipeline's `run(params=...)` accepts, or Re-analyze
  drops it silently. `type="fixed"` and keys starting with `_` are display-only.
- The `why` is generated at analysis time and must say what actually happened, not what was requested —
  use `params_spec.skipped()` for add-ons that were skipped, and name the derivation for `auto` values.
- The UI sends only the fields you changed; `null` clears one back to automatic (`/api/rerun` merges over
  the previous job's params). Never send the whole panel back, or auto-derived thresholds become pinned.
- Column choices come from `params_spec.real_obs()` (drops qc_pass, leiden, …); bulk covariate choices drop
  columns confounded with the design factor.
- `result["params"]` still carries the flat values for the agent, codegen and re-runs — keep both updated.

TODO: CellTypist on a real (online) run; RNA velocity (scVelo) is the one publication-checklist item not
covered, and needs spliced/unspliced counts most datasets do not ship.
