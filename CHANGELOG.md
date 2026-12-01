# RNAseq Bench changelog

## 3.10.2 — 2026-12-01
- **The Start command no longer restarts the app after you quit.** With `Start RNAseq Bench.command` (Terminal mode) the server
  ran inside `exec … | tee`; `exec` in a pipeline does not replace the script, so when the server stopped the launcher
  fell through into the double-click branch and started a second server. It now stops with the server. The
  double-clicked app was not affected. (Same fix as Paper Reader 1.6.2 and BioCanvas 1.2.3.)

## 3.10.1 — 2026-11-22
Fixes from a read-only audit of all the desktop apps.
- **The single-cell example no longer writes inside the app.** Scanpy's download went to `./data`
  relative to wherever the launcher started, which is the app bundle itself — a 5.8 MB file ended up
  inside `RNAseq Bench.app`. It now downloads and caches under
  `~/Library/Application Support/RNAseqBench/examples`. A related trap is gone too: a failed cache
  write used to throw away a perfectly good download and silently hand you simulated data instead,
  so an app that could not write to its own folder would quietly stop using the real PBMC dataset.
- **The assistant's model list is current** — Sonnet 5.5 by default, Opus 5.5 and Haiku 4.5 as
  fallbacks, instead of the 4-series ids.
- **Asking a bulk analysis to colour cells by a gene returns a clear "not available" instead of a
  server error.** It has no cells to colour.
- **Tightened the check that keeps a job's downloads inside that job's folder.** It compared text, so
  a job whose id merely began with another's could pass; it now compares paths.
- `tests/test_activity_case.py` no longer fails when run against the small offline copies of the
  networks in `tests/res_offline`. Those are upper-cased for both organisms, so the "this is what the
  old bug looked like" control cannot apply there and is now skipped, with a line saying so. Against
  the real networks it still runs and still catches the bug.

## 3.10.0 — 2026-10-07
- **Light or dark, your choice.** A *Light | Dark* switch sits under **Appearance** in the sidebar, on
  every page, in both the app and the browser version. Until you pick, nothing changes: the app keeps
  following your Mac's own light/dark setting, exactly as before. Your choice is remembered and now
  applied *before the page is drawn* — the old moon button applied it at the end of the page, so
  opening the app with the non-default theme showed a flash of the other one first.
- The switch replaces that moon button, which was also hidden on narrow windows — including inside
  Toolbox Launcher's frame, where it was the one place you could not reach it.
- **Contrast.** Checked every piece of visible text against the surface behind it, in both themes, on
  the home screen and on a finished report. Three colours missed the 4.5:1 the tools are held to and
  were darkened: secondary text in light (4.39 → 4.64 on the chip grey it sits on), and the warning
  colour in the app (4.47 → 4.97) and in the browser version, where the bold text in a warning box
  sits on a tint made from that same colour (4.33 → 4.68). Everything else already cleared it; dark's
  weakest was 5.6:1.
- Figures are unchanged in both themes — they keep their white background and their own colours, since
  they are the same images you download and put in a paper. They sit on a white mat so they stay
  readable in dark.

## 3.9.3 — 2026-10-01
- **Fixed: a bulk analysis left worker processes running after the app quit.** PyDESeq2 runs on a
  joblib worker pool, and those processes are forked by joblib rather than started by the app, so the
  tidy-up on quit — which only knew about processes it had been handed — never saw them. After a bulk
  or pseudobulk analysis, four processes of about 60 MB each plus two small trackers — roughly 270 MB
  in all — stayed alive and re-parented to the system for **about five minutes** after the window was
  closed, until joblib's own idle timeout ended them. So it was a window, not a permanent leak, but
  the app is meant to be gone when you close it. Quitting now reads the process table and ends
  everything below the server, whoever started it.
- **The pool also shuts down when an analysis ends**, instead of idling for five minutes in case
  another one arrives. A finished bulk analysis no longer leaves ~250 MB of idle workers behind while
  you read the results.
- `tests/test_lifecycle.py` now starts a real worker pool and checks none of it survives a quit. It
  finds the worker processes by its own reading of the process table rather than by calling the code
  it is testing, so a broken or missing sweep fails the test instead of reporting nothing to check.

## 3.9.2 — 2026-10-01
- **Fixed: a running analysis could report an error it had not had.** Each step rewrote `status.json`
  in place, truncating it before writing, while the page polled that file every 1.5 s and the
  assistant read it directly — so a poll could catch it empty and fail. Measured here, a plain write
  was caught half written on **7% of reads** (3,192 of 44,580) under load. Job files are now written
  beside the original and renamed over it, which is atomic, so a reader always gets one complete
  version or the other: 0 torn reads out of 76,783. This covers `status.json`, `result.json` and
  `request.json`. Found by the MassSpec Bench session, which hit it as a 500 mid-analysis.
- The one place that polled a re-run's progress without checking the reply now retries instead of
  giving up, so a poll that does not arrive is no longer reported as a failed re-run.

## 3.9.1 — 2026-10-01
- **Fixed: pathway and transcription-factor activity was wrong on mouse data.** Mouse gene symbols were
  upper-cased before being scored against PROGENy and CollecTRI, but those networks are themselves
  mouse-case (`Tmprss2`, not `TMPRSS2`) — only 16 of PROGENy's 5,202 mouse targets are upper-case. In a
  **bulk** analysis the step failed outright and reported itself as skipped, so the per-sample heatmap,
  the group table and the whole transcription-factor section were lost. In **single cell** it did not
  fail, which was worse: it scored one or two of the fourteen pathways from the few genes that happened
  to match, and showed them as the answer.

  Gene names are now translated into whichever spelling the network uses, so a mouse table works whether
  it is written `Tmprss2` or `TMPRSS2`. On the mouse example this restores the activity section from one
  figure to four, with all 14 pathways and 190 transcription factors. The generated script carries the
  same fix. (Gene-set enrichment is unaffected and still upper-cases mouse symbols — correctly, because
  Enrichr's libraries are upper-case for every organism, `KEGG_2019_Mouse` included.)

  **If you ran a mouse analysis before this, open it and press Re-analyze** to get the missing sections.
- **A partial activity result now says so.** If fewer than half the pathways or factors can be scored,
  the analysis says how many and why instead of presenting the few that worked as the whole picture.
- **Back and Forward move between analyses.** The address bar already carried the open analysis so a link
  could be shared; the browser's history now follows it, and Back from an analysis returns to the one
  before it rather than leaving the app.
- **Fixed: the agent test stamped today's date on one of your analyses.** `tests/fake_agent_test.py` ran
  against the most recent real single-cell job and wrote a figure into it, which pushed that analysis to
  the top of Recent with the wrong date. It now works on a throw-away hard-linked copy.

## 3.9.0
- **RNAseq Bench quits when you close it.** Closing its window — the browser tab it runs in — stops the
  server a few seconds later, and quitting it in the Dock stops it at once. Nothing is left listening on
  port 8765 and no analysis is left running. Reloading the page does not stop it. Before this, the app kept
  running after its window was closed and had to be stopped from the sidebar or with
  "Stop RNAseq Bench.command", which is how a Mac ended up with idle copies of it.

  How it knows (`server/lifecycle.py`): the open page holds a connection to the server that drops the moment
  the window goes away, and sends a heartbeat besides. Six seconds with nothing connected after such a drop
  and the server stops; three minutes with nothing connected at all covers a browser that crashed. The
  launcher now stays alive alongside the server, so the app is a real entry in the Dock and the server stops
  when the launcher is killed — which is what quitting from the Dock does, with a signal no script can catch.
  An analysis in progress now warns you before you close the window.

### Earlier in 3.9.0
- **Click a gene, see what it is.** Every gene name in a result table — markers, DESeq2, pseudobulk, genes of
  interest — and the gene shown in the UMAP explorer now opens a dossier beside the results. It shows:
  - the row you clicked, so the fold change and adjusted p stay in view;
  - NCBI Gene: name, location, aliases, RefSeq summary;
  - UniProt: function, localisation, a domain map, disease involvement;
  - KEGG pathways, each linking to the map with the gene highlighted;
  - AlphaFold: how much of the predicted structure is confident, with a plain reading of what the rest means;
  - PubMed: the paper count, the most relevant and the newest papers, and a box to narrow them with a term
    such as your tissue.

  It is built on Biopython (Entrez, UniProt, KEGG REST, alphafold_db). Everything is looked up live and nothing
  from your analysis is sent — only the gene symbol.
- **Each database stands alone.** One that cannot be reached, or does not answer within 25 s, becomes a note
  naming it, and the others still show. Biopython's own Entrez default is three tries 15 s apart with no
  timeout, which offline meant nearly a minute of spinner, so the dossier now uses one quick retry and a
  deadline. A complete dossier is kept for two weeks, so reopening a gene is instant and works offline. A
  partial one is not kept, so the missing parts are tried again next time.
- **It says what it matched.** An alias resolves to the official symbol and says so (HGPS → LMNA). Mouse
  symbols are recognised by their case (Lmna), and the species can be switched. A non-coding gene says it has
  no UniProt entry rather than showing an empty panel. A heavily cited symbol suggests narrowing the paper
  search, and warns when the symbol is also an ordinary word.
- **Open in Structure Bench.** The AlphaFold section links to Structure Bench, the new sister app, which opens
  the same protein in 3D and maps variants onto it. It checks first that the app is running, and says so
  when it is not.
- The assistant has a `gene_dossier` tool. It may cite only the PMIDs that tool returns, never a paper from
  memory.
- Settings has an optional email for NCBI, which asks programs to identify themselves.
- **Reports download with a dated name:** `date_toolname_report`, for example
  `2026-09-23_RNAseqBench-SingleCell_report.pdf` or `…_RNAseqBench-Bulk_report.pdf`. The date is the day the analysis ran,
  so a report saved again later still carries the date of what it shows. It used to be `report.pdf` every time, which
  collided in Downloads and said nothing about what it was.

## 3.8.1
- **The web version reports QC properly.** matplotlib runs in Pyodide, so it now draws the same figures the
  desktop app does: violins of genes, counts and mitochondrial percent with the cut-offs marked and removed
  cells in red, counts-versus-genes coloured by mitochondrial percent, and the twenty highest-expressed
  genes — which is also the ambient-RNA view. A breakdown says how many cells each cut-off removes, and the
  figures redraw as you move a threshold, so a cut-off can be judged before a run is spent on it.
- Also added: mean-variance and scree plots, cell cycle phase and a dissociation-stress score per cluster,
  and colouring the UMAP by that score.
- Two bugs found by testing the failure paths rather than the happy one. The buttons were clickable before
  Python finished loading, and a click that failed disabled the example permanently. And with no cell-cycle
  genes in the data both scores were zero, which the phase rule read as G2/M — reporting **100% cycling** for
  a dataset containing none of the genes. It now says *not assessable* and how many of the set were found.

## 3.8
- **New: a browser-only web version** (`source/webapp/`). Three static files, no server, nothing uploaded —
  QC with adaptive cut-offs, normalisation, variable genes, PCA, exact neighbours, Leiden clustering, UMAP
  and marker genes, all computed in the tab. Deploys to Cloudflare Pages as-is.
- What it omits, it omits honestly. scanpy, anndata, PyDESeq2 and harmonypy cannot run in WebAssembly —
  their dependencies (numcodecs, google-crc32c, numba, torch) have no wasm builds, which was tested in a
  real browser rather than assumed. So differential expression, batch integration, annotation and gene sets
  are absent rather than replaced by weaker stand-ins, and the page says which and why. The steps that are
  there call the same libraries scanpy calls underneath: scikit-learn for PCA and neighbours,
  igraph.community_leiden for clustering, a vectorised rank-sum for markers.

## 3.7
- **One button starts an analysis, not two.** The GEO panel had its own Download & analyze sitting above
  the settings, so that route reached a running analysis without ever passing them — which is how the
  settings could be skipped. GEO now only picks files; the single button at the bottom runs whichever
  source is set up and names what it will do, "Run analysis" or "Download & analyze (2 files)". With
  both an upload and GEO files ticked it stays disabled and says to clear one.

## 3.6.1
- **The example datasets were not going through the settings confirmation.** Both of them download and
  analyse, so they now do — 3.6 gated Run analysis and GEO's Download & analyze but left these two.
- **A running analysis can be stopped**, from the progress screen or from the sidebar card, including
  during a GEO download. Cancellation is cooperative: the pipeline checks between steps and stops there,
  so it never leaves a half-written .h5ad or PDF behind. A stopped run is recorded as stopped rather
  than as a failure, and earlier analyses are untouched.

## 3.6
- **The analysis settings now sit below the data, and have to be acknowledged before anything runs.**
  They used to sit above the upload box where they were easy to scroll past, and both Run analysis and
  GEO's Download & analyze would start straight from the defaults. The order is now data, then settings,
  then a confirmation, then the button. Changing a setting after confirming clears the confirmation, so
  an edit cannot slip through unseen, and the GEO path is gated the same way — it is the one that costs
  a download as well as a run.
- Disabled buttons now look disabled. The Run button greys out until there are files and the settings
  have been confirmed; it previously stayed fully coloured while doing nothing when clicked.

## 3.5.3
- The batch-correction choice is now on the upload form as well, not only in a finished analysis's
  Parameters section: Auto, Harmony, scVI or Off. It had been left as a "Harmony batch integration"
  checkbox, so scVI could only be picked by re-analyzing.

## 3.5.1
- **Fixed a marker panel that had been mislabelling ordinary clusters as proliferating.** The panel was
  MKI67, TOP2A, STMN1 and TUBA1B — but tubulin and stathmin are broadly expressed, TUBA1B in 40–90% of
  cells in a post-mitotic epithelium, so they dominated the score. On choroid plexus it named eight
  clusters "Proliferating" where MKI67 was detected in 2% of cells. Replaced with markers specific to
  cells actually in S/G2/M. A genuinely cycling population still scores 2.58 with MKI67 in 67% of its
  cells; the false one drops to 0.30, below any label.
- A cluster named by profile similarity must now have the same cell type as its own best match, rather than only a matching expression profile.

## 3.5
- **scVI is available as a second integration method, and the app measures which one your data needs.**
  Before integrating, it measures two things: how much of a cell's neighbourhood is its own batch beyond
  what batch sizes explain, and how far apart the batches are in genes detected per cell. Those decide
  the method, and the reasoning is reported in the run and in the Parameters section. Harmony corrects
  the principal components in seconds; scVI models the counts with batch and per-cell library size as
  explicit terms, which costs minutes but is the right tool when batches differ in depth — Harmony moves
  cells within the components and cannot repair a library sequenced a third as deeply. Choose `auto`,
  `harmony`, `scvi` or `off`; scvi-tools is in the optional requirements block, and `auto` falls back to
  Harmony with a note when it is not installed.
- **When batches barely overlap at all, the run says so instead of quietly merging them.** Near-total
  separation is what a strong batch effect looks like, and equally what two different tissues or
  timepoints look like; integrating the second case removes the difference being studied.
- Fixed: the similarity pass that names clusters could spread one label across a whole neighbourhood of
  clusters — on a finely divided epithelium it produced eight clusters all called "Proliferating". A
  cluster now needs direct marker support for that panel as well as a matching profile.

## 3.4.1
- **How it works** expands in the sidebar into Single-cell and Bulk, so either pipeline is one click away
  rather than two. Clicking the heading again collapses it and returns you where you were. The in-page
  toggle and the sidebar stay in step, and that toggle now sits on the left, aligned with the text.

## 3.4
- **New: "How it works" in the sidebar.** Every step of both pipelines — twelve for single-cell, eight
  for bulk — with a schematic of the idea, what the step does, and why it is done that way. The
  illustrations are diagrams of the reasoning rather than miniature figures: the real figure for your own
  data is already in the report. It covers the things that are easy to get wrong — why cut-offs come from
  your data instead of a fixed number, what a doublet looks like, why the distance between two far-apart
  clusters on a UMAP means nothing, why dispersion is shrunk toward a trend, and why cells from one
  animal are summed per sample before anything is tested.

## 3.3.7
- The mark's axes carry tick marks, in the sidebar, the tab icon and the launcher icon.
- The masthead runs horizontally again — mark on the left, name and byline beside it — with the wordmark
  a size smaller so all three lines fit without wrapping.

## 3.3.6
- **The launcher icon, the browser tab icon and the in-app mark are now the same UMAP panel.** The icon is
  generated by `macos/make_icon.py` from the same coordinates as the SVG in the UI, rather than kept as a
  checked-in image, so the two cannot drift apart; build_mac.sh copies it into the bundle on every build.

## 3.3.5
- The mark is now a **UMAP panel**: a rounded plot area with x and y axes and the populations sitting
  inside them, rather than a disc. Axes are drawn in the muted token so they hold against the panel fill
  in both light and dark themes.

## 3.3.4
- *created by Paul H. Kim, Ph.D.* is set in italic, in the sidebar and under the hero title.

## 3.3.3
- The sidebar masthead now reads **RNAseq Bench — created by Paul H. Kim, Ph.D.**, with a larger mark and
  wordmark. It stacks rather than sitting in a row, since a wordmark this size will not fit beside the
  mark in a sidebar, which widened slightly to suit. The duplicate line in the footer is gone.

## 3.3.2
- Cleaner animation: cluster tails are truncated so populations stay compact instead of spraying stray
  cells, and the scattered points are cut from 2% to 0.4% and placed around the structure rather than
  across the whole frame. At 7,000 cells a plain Gaussian tail reads as dirt on the screen rather than
  as biology.

## 3.3.1
- The home animation now draws **7,000 cells in 14 populations** — the density of a real embedding rather
  than a sketch of one — in a brighter palette, batched one fill per population so it holds 60fps. The
  progress view gets the same treatment at 3,200 cells.
- Cells now start as a diffuse version of the final structure instead of uniform random positions, so the
  opening frames look like unintegrated data rather than static.
- The hero copy carries a halo in the panel colour so it stays readable over the cloud, with the
  gradient headline excluded — a shadow behind clipped-gradient text paints straight over it.

## 3.3
- **Draw a loop around cells on the UMAP and ask what they are.** "Select cells" in the explorer turns
  the cursor into a lasso; enclose any group — a cluster, part of one, a bridge between two — and the
  app reports what the selection is made of and ranks the genes that separate it from every other cell,
  with the percentage expressing inside and outside. This is the interactive exploration commercial
  viewers are bought for. It says plainly that it is a ranking and not a test: the cells were picked by
  eye from a map built out of the same expression values, so the p-values behind it are optimistic by
  construction, and a claim about a condition still needs the sample-level comparison.
- **The home page animation looks like single-cell data.** One dominant population with a long tail of
  smaller ones, clusters that are elongated and tilted rather than round, thin arms bridging neighbours,
  and a scatter of stray cells — instead of evenly spaced circular blobs. It is also confined to the left
  half of the hero, since the upload panel covers the right and everything drawn under it was invisible.

## 3.2.9
- **Every figure can now be downloaded as vector PDF**, next to the PNG. Journals want vector for
  anything containing text, and a 200 dpi raster is what gets a figure sent back at proof stage. The
  large scatters are drawn rasterized, so points stay an embedded image while axes, tick labels and gene
  names remain editable text — the volcano PDF is smaller than its PNG and opens in Illustrator or
  Inkscape for figure assembly.

## 3.2.8
- **RNAseq Bench — created by Paul H. Kim, Ph.D.** The byline appears under the title, in the sidebar, on
  every page of the PDF report and in the header of every generated script.
- **The sidebar tracks a running analysis.** A live card shows what is running, how far along it is and
  what step it is on, so you can keep reading a finished result — or start from the home page — while
  another run works. It disappears when the run finishes.
- **Recent analyses in the sidebar**, for moving between runs without going back to the home page. Runs
  of the same dataset are labelled with the time they ran, since that is all that distinguishes them.
- **The running screen shows the cells clustering.** Points start scattered and grey, and settle into
  coloured groups as the analysis proceeds — driven by real progress, not a timer, so the clusters are
  only fully formed once clustering has actually happened. The home page animation now re-seeds and
  re-clusters continuously, with cluster halos fading in once the groups settle. Both respect
  prefers-reduced-motion.
- Fixed: **the bulk example failed in the packaged app.** build_mac.sh never copied `examples/` into the
  bundle, so the home page's GSE96870 button returned a server error — while working fine from source.

## 3.2.7
- **Feature plots are drawn the way published ones are.** Cells with no detected expression are light
  grey and only expressing cells are coloured, on a white-to-red scale. On the previous viridis scale
  zero was dark purple, so a gene detected in 1% of cells — which is most genes worth plotting — painted
  an almost uniformly dark panel and its signal was invisible.
- **New figure: top changed genes across cell types.** A volcano per population answers "what changed
  here?" one population at a time. The question usually asked of a condition comparison is the reverse:
  for the genes that changed, is this a tissue-wide shift or is one cell type carrying it? The genes with
  the largest overall change are shown against every cell type that could be tested, coloured by fold
  change with significance marked, and the caption says which reading applies.

## 3.2.6
- **Dissociation stress is now scored and reported.** Warm enzymatic dissociation makes tissue transcribe
  immediate-early and heat-shock genes (FOS, JUN, EGR1, HSPA1A…) within minutes; the cells that respond
  most cluster together and are readily mistaken for a cell type. Jovic et al. (Clin Transl Med 2022)
  name this as a principal pitfall of scRNA-seq. Each cell is scored against the van den Brink et al.
  (2017) signature, the score appears on the QC UMAP, and a cluster that stands out from the rest is
  flagged with the remedy — dissociate at 4 °C or with a cold-active protease. The gene set is
  restricted to immediate-early and chaperone genes: the fuller published list contains genuine markers
  of fibroblasts and muscle, which would flag real populations as stressed.

## 3.2.5
- **The most abundant cell type was the least likely to be named.** Cluster labels are scored as a
  z-score across clusters, so when one population occupies many clusters its markers are high in most of
  them, none stands out, and all of them fall below the confidence threshold — exactly backwards. On a
  choroid plexus dataset that left six clusters and 36% of the cells "Unassigned" while their own best
  match was the epithelium the run had already named elsewhere. Clusters that match no panel on their own
  are now compared against the clusters that were confidently named, and take that label when their whole
  expression profile matches one closely (on real data, clusters of one type correlate 0.91-1.00 while
  genuinely different types stay below 0.80). The same run now leaves 7% unassigned, and says which
  clusters were labelled this way rather than by their own markers.

## 3.2.4
Found while comparing a run against a published choroid plexus figure.

- **Choroid plexus epithelium, ependymal cells and pericytes are now in the marker panel.** The generic
  EPCAM/keratin epithelial panel does not describe a brain-barrier epithelium, so on a choroid plexus
  dataset the largest population — 78% of the cells — came back as "Unassigned" and the annotation bore
  no resemblance to the published one. Those clusters are now labelled.
- **Ambient RNA is now reported.** Transcripts from lysed cells end up in every droplet, and in a tissue
  with one dominant secretory population that is severe: in the dataset above TTR was 9.5% of all counts
  and was detected in 100% of the macrophages, neurons, pericytes and endothelial cells, none of which
  transcribe it. Nothing fails, so it is invisible unless you look — every population simply resembles
  the dominant one and the map separates poorly. The run now names the genes responsible and points at
  CellBender/SoupX/DecontX, which must be run on the raw droplets before analysis here.

## 3.2.3
- **Your past analyses are listed on the home page again — all of them.** The list used to come from the
  browser's own storage and only recorded runs you had opened yourself in that browser, so anything
  started by the assistant, re-run from the Parameters section, or opened elsewhere was unreachable
  without knowing its id. It now comes from the server (`GET /api/jobs`), and each card shows what the
  run found (cells and clusters, or genes up and down), its id and its date. Runs that ended in an
  error are listed too, greyed out, with the reason.

## 3.2.2
Found while reproducing a published figure from GEO: GSE264154.

- **A cluster that is essentially one sample is now flagged.** In that dataset one donor's library was
  sequenced about a third as deeply as the others, and Harmony cannot merge a difference in how much was
  detected. It formed its own clusters covering 54% of the cells — half the UMAP was one library. The
  run now says which sample, how much of the data it is, and how its depth compares with the rest.
- **The adaptive upper gene cut-off could land above the busiest cell**, which is not a threshold but a
  number that removes nothing (it read 260,047 on a dataset whose deepest cell had 19,057 genes). It is
  now capped at the observed maximum, and the Parameters section says when that happened — routine in
  single-nucleus data, where the spread of gene counts is wide.

## 3.2.1
Everything here was found by running v3.2.0: on real GEO data, and on the packaged Mac app rather than
from source.

Fixes — the Mac app
- **Downloads that need the network now work.** The app's Python ships no CA certificates and does not
  read the keychain, so every `urllib` download failed with a certificate error: PROGENy and CollecTRI
  reported "needs internet" on machines that had internet, while gene sets (which use a different HTTP
  library) worked. All TLS clients now use certifi.
- The launcher installs the expert add-on packages separately from the ones the app needs to run, so a
  failure there can no longer stop the app from starting, and it cannot downgrade numpy/pandas/scanpy to
  satisfy an add-on.
- `liana` (cell–cell communication) is unavailable on this stack: releases new enough for the current
  anndata require pandas 2, and the rest of the analysis runs on pandas 3. The step now says so plainly
  instead of failing with a type error; nothing else is affected.
- build_mac.sh wrote the versioned zip one directory above the app.

Fixes found by running real GEO data (GSE113957)
- **Only the first GEO series matrix was read.** A series sequenced on two instruments ships one per
  platform; the smaller one sorted first, matched almost nothing, and every sample annotation was
  discarded. All series matrices are now merged.
- **With no metadata, samples were split into arbitrary halves called A and B** and compared as though
  that meant something. That split is now refused with instructions, and a name-inferred grouping is
  flagged for checking rather than reported as fact.
- **RefSeq gene IDs (NM_/NR_) are now mapped to symbols** (UCSC refGene). Without this, gene sets,
  PROGENy and CollecTRI matched nothing and reported themselves as skipped.
- Numeric annotation columns such as `Copies` were analysed as if they were samples.
- GEO characteristics are free text: ages like `8yr` or `2yr3mos` made the whole column non-numeric, so
  a continuous variable became a 77-level categorical; `Male`/`male` were separate levels. Both are now
  cleaned, and the merge is reported.
- The generated script now sets its own certificate bundle, and each optional step runs under a guard so
  one unavailable resource prints "[skipped] …" instead of ending the script.
- Sub-clustering reported the number of cells left after quality control as though it were the number
  selected.
- Changing only the compared level so that it matched the reference was not caught before re-analysis.

## 3.2
New — expert analyses
- **Bulk**: pre-ranked GSEA (Hallmark, GO BP, KEGG, Reactome); PROGENy pathway and CollecTRI
  transcription-factor activity, for the contrast and per sample; a genes-of-interest panel;
  covariate-adjusted PCA.
- **Single-cell**: static feature plots, UMAP split by condition, cluster→label and label→condition
  alluvials, CellTypist annotation, PROGENy activity per population, PAGA + diffusion pseudotime,
  LIANA ligand–receptor analysis, silhouette per resolution, sub-clustering of a previous job's
  clusters, and GSEA on the pseudobulk comparison.

New — the Parameters section
- Every analysis now carries a **Parameters** section: each choice the pipeline made, the value it
  used, where that value came from (derived from your data / chosen by you / built-in default /
  fixed) and a plain-language reason. Change anything and press **Re-analyze**.
- Only what you change is sent, so the rest still adapts to your data; clearing a field returns it
  to automatic.
- The section is also an appendix in the PDF report, and the assistant reads it before discussing
  or changing a parameter.

Fixes
- Choosing a covariate that describes the same split of the samples as the design factor crashed
  DESeq2 with "Singular matrix". Such columns are now detected before the fit and explained, are
  not offered as covariates, and are no longer suggested by the PC-association advice.
- The generated script covers the expert add-ons that a job actually ran, and its requirements line
  lists the packages they need.
- The PDF report header said TRANSCRIPT LENS.
- Pipeline-derived cell columns (qc_pass, leiden, …) are no longer offered as batch, sample or
  condition columns.

## 3.1.3
- No more "running" dialog: the server runs in the background; stop it from the sidebar ("Quit RNAseq Bench") or with "Stop RNAseq Bench.command".

## 3.1.2
- The .app declares arm64 (LSArchitecturePriority) and the launcher re-executes natively if macOS started it under Rosetta — this was why package installs from the app tried to compile Intel wheels.

## 3.1.1
- Launcher: rebuilds a broken package environment instead of failing; only uses a Python matching the Mac's chip (no Rosetta builds); the rename no longer moves the venv.

## 3.1
- Renamed to **RNAseq Bench** (was Transcript Lens). Existing analyses, packages and the API key are
  moved automatically to ~/Library/Application Support/RNAseqBench and ~/.rnaseq-bench on first launch.

## 3.0.1
- Python 3.13 supported (tested); 3.14 explicitly rejected with an explanation (no harmonypy wheel, scanpy import error).

## 3.0 — rebuilt and re-tested from a clean install
Fixes
- Single-cell runs crashed at "Scaling and PCA" with *"Both input arrays must be (arrays of) 3-dimensional
  vectors"* on current NumPy (2.5+): the PCA knee finder used np.cross on 2-D points. Rewritten.
- Scrublet was silently skipped on fresh installs (needs scikit-image) — now installed; every skipped step
  is logged with its traceback.
- LFC shrinkage silently did nothing whenever the alternative level sorted before the reference
  (e.g. HGPS vs WT); the reference level is now the baseline of the design in bulk, pseudobulk and scripts.
- featureCounts-style tables (Chr/Start/End/Strand/Length columns) were mis-detected as single-cell and
  then failed to parse; type detection now looks at sequencing depth and column names, not column count.
- Generated scripts: multi-sample 10x loading, per-sample sheet (sample_metadata.csv), samples without a
  factor value dropped, reference baseline — the bulk script now reproduces the app's numbers exactly.
GEO import
- RAW.tar handled recursively (per-sample .tar.gz, per-sample folders, junk files ignored); per-sample 10x
  triplets / .h5 / .csv.gz / HTSeq count files are stacked and named by their GSM prefix.
- Series-matrix annotations join onto stacked samples through the GSM prefix, so genotype/treatment
  columns are available for pseudobulk without extra files.
- .xlsx count tables, transposed tables, comment lines and odd encodings are read; empty droplets are
  dropped early when a raw (unfiltered) matrix is given.
- Download progress in MB; better pre-ticked files; certificate fallback; clear error messages.
App
- Launcher rewritten: detects an older running copy and replaces it, re-installs packages when
  requirements change, self-tests the install, writes a log. "Run self-test.command" added.
- Settings: "Test key & list models" — the model list comes from your key; retired models fall back.
- Failed runs show a "Technical details" panel with traceback + package versions.

## 2.3
- Failed analyses now show a 'Technical details' panel with the full traceback and package versions (Copy button).

## 2.2
- 10x matrix loading fixed: reads matrix/features|genes/barcodes directly (gzipped or not, any file names);
  multiple GSM-prefixed samples are stacked with the prefix stored as `sample`.
- Version number shown in the sidebar and in the app/zip name.

## 2.1
- GEO import: falls back to certifi root certificates (macOS python.org builds); shows the real network error.

## 2.0
- Standalone app: modern UI, GEO import, Claude assistant, code viewer, PDF reports, Mac app bundle.
