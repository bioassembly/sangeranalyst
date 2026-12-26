# AGENTS.md

Astro static site for SangerAnalyst — single page (`src/pages/index.astro`), vanilla CSS (`src/styles/global.css`), unit tests in `tests/*.test.mjs`, browser tests in `tests/browser/`. No Tailwind, no MDX. Client scripts live in `src/scripts/`:

| Script | Role |
| --- | --- |
| `app.js` | Page logic: inputs, requests, result tabs, exports |
| `traceviewer.js` | ABIF parser, placement of paired reads, trace drawing |
| `results.js` | Alignment, map, and peak presentation |
| `outputs.js` | Output keys, file names, and exported text |
| `sequtils.js`, `runstate.js` | FASTA, primer, and file-name helpers; request generations |
| `batch.js`, `batchPanel.js`, `zip.js` | Batch logic, its controls, and the ZIP writer |
| `reference.js`, `referenceReport.js`, `referencePanel.js` | Reference alignment, its text and table output, and its controls |
| `evidence.js` | Calls and scores of each read at a FASTA position |

Only `app.js` and the two `*Panel.js` files touch the page. Keep the others free of DOM access so Node can test them. `traceviewer.js` draws on the canvases it receives.

## Commands

```bash
npm ci            # install
npm test          # run Node unit tests (ABIF parser, Mott trim, primer, FASTA/report helpers)
npm run dev       # dev server (http://localhost:4321/sangeranalyst/)
npm run build     # build to dist/
npm run preview   # serve dist/
```

CI (`.github/workflows/ci.yml`) runs unit and browser tests, builds the site, and checks the generated HTML on PRs and pushes to `main`. Run `npm test`, `npm run test:browser`, `npm run build`, and `npx --yes html-validate dist/index.html` before pushing changes to the app. Browser tests use a server that already runs on port 4321. Set `SANGER_TEST_PORT=8080` to test another checkout beside it.

## Commits

Use Conventional Commits for new work. Choose a lowercase type that describes the change and write an imperative subject, for example `feat: add single-read analysis`, `fix: preserve trace zoom`, or `docs: update the usage guide`. Add a scope when it helps, as in `fix(viewer): preserve trace zoom`. [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/)

## Deploy — GitHub Pages via Actions

- Push to `main` → workflow builds `dist/` and deploys via `actions/deploy-pages`. Live at https://bioassembly.github.io/sangeranalyst
- One-time manual switch required: repo **Settings → Pages → Source must be "GitHub Actions"** (was legacy branch deploy before the Astro migration).
- Site is served under `/sangeranalyst/`. Base path is baked into URLs at build time (`astro.config.mjs`, overridable via `SITE_URL`/`BASE_PATH` env). In templates use `import.meta.env.BASE_URL`; in client code use `document.documentElement.dataset.base`. Never hardcode root-absolute asset paths like `/assets/...`.

## Backend is external — not in this repo

- Analysis runs on a remote API: `https://shiddharta.pythonanywhere.com/process`. Nothing about trimming/alignment logic can be changed here; this repo is UI only.
- `BACKEND_URL` (top of `src/scripts/app.js`) auto-switches: pages served from `localhost`/`127.0.0.1` target a local backend at `http://127.0.0.1:8000/process`; everything else hits production.
- Feedback form posts to a Formspree endpoint (`FORMSPREE_ENDPOINT` in `app.js`).

## API contract (frontend ↔ backend)

POST one or both `.ab1` uploads in `fileF` and `fileR`. Single chromatogram mode always uses `fileF`. The request accepts optional `primerF` and `primerR`, the three analysis settings, and manual ranges in `trimF` and `trimR`. Manual ranges are inclusive and use one-based original read positions.

`data.outputs` supplies FASTAs and reports for paired consensus, individual reads, and primer-trimmed results where available. `consensus_strict_iupac`, `consensus_full_iupac`, and `primer_trim_iupac` are present only when both reads show the same secondary peak. Use `data.summary.alignment` for coordinates, per-output spans, coverage, and trace links. The text reports provide a fallback for older API responses. `data.analysis` supplies primer outcomes and records the applied settings. Display each item in `data.warnings` as text in its own warning box. Keep the detailed overlap reason in the downloadable report. `data.summary.reads` and `data.summary.overlap_check` feed the batch summary. Older servers omit them. A read's `mixed_signal` gives the .ab1 bases where double peaks continue. `mixedSignalOf` finds the warning about them by its text, so the page can link to the first base.

Every response carries a request ID: `analysis.request_id`, or `request_id` in an error. The server log uses its first eight characters, so show only those.

## Coupling points & gotchas

- Element IDs are the coupling point between `index.astro` and `app.js` (`fileF`, `fileR`, `swapReadsBtn`, `mottCutoff`, `qPhred`, `secPeak`, `primerF-file`/`primerF-text`/`primerF-label`, `primerR-*`, result `<pre>`s `strict`/`full`/`primerTrim` and their `Report` counterparts, `loadDemoBtn`). Update both sides together.
- Preserve the original blue theme, page width, header, and form layout. Results use a Quarto-style output tabset (High confidence, Full merge, optional Primer trimmed) with native ARIA tab keyboard navigation. Input chromatograms load client-side as soon as reads are selected or the demo is loaded; the analysis API is not needed to display traces. Final sequences and read alignments come from the API. `results.js` extracts paired-read alignment blocks from reports without changing coordinates or spacing. Primer-trimmed output crops the existing server alignment to the retained consensus span, preserving oriented-read positions and recalculating identity/gap metrics for that span.
- `traceviewer.js` provides `parseABIF` and the input chromatogram viewer, including zoom, pan, orientation, and quality overlays. Keep its canvas/control IDs in sync with `app.js` and `index.astro`. Demo, drop, and swap operations must refresh both traces after updating the read files. Keep ABIF parsing and quality tests when changing presentation.
- Balanced peak scaling uses one linear scale per visible read and explicitly marks tall peaks that exceed the plot; Fit all peaks displays the full signal. Scaling is visual only: secondary-peak ratios always come from the original traces. The marker picker and the ruler above each trace use original .ab1 positions, and base labels follow the displayed orientation. Secondary peaks are screened only on the server. Its response includes original-read candidates down to 1% across the full read, so the viewer can filter changed Mott windows and thresholds without re-screening. The consensus uses only candidates inside its request Mott window and threshold. Changing files clears the cache; settings changes retain it. On-canvas calls use separate primary and secondary letter rows.
- `placeReads` previews paired traces on shared columns: it aligns the analysis windows with the scores of the analysis and lets the score choose the strand. `beatsChance` in `reference.js` rejects overlaps that unrelated reads could share. Each trace then starts at its own first base. `alignReads` repeats this when the analysis windows change. The server applies its own overlap test, so a borderline pair can differ from the preview. With a validated overlap, the traces stand on the columns of `summary.alignment` instead (`tracePlacement` in `results.js`, `followAnalysis` in `traceviewer.js`), so they match the result.
- This repository is public and the backend is private. Do not copy analysis rules or thresholds from the backend into this repository without the owner's approval. The owner approved the four alignment scores in `traceviewer.js`.
- `renderConsensusHtml` highlights bases on FASTA sequence lines and adds trace links where coordinates are available. `extractCleanFasta` takes the FASTA header and sequence from the report for export.
- Output keys and file labels live in `outputs.js`. The result view, the batch ZIP, and the reference alignment all use them, so a new output needs one entry in each table there.
- Manual edits map a position of the automatic FASTA to another base, or to `DELETED` in `outputs.js`. All positions on the page count deleted bases. Only the edited FASTA does not, so convert its positions with `automaticPosition`. A deleted base is a button without text, so the text of a FASTA box always equals its export.
- File inputs pre-validate on change: ABIF magic bytes + 5 MB size, inline error `<div class="file-err">` inserted after the input (`fileFErr`/`fileRErr`). Backend errors are mapped: 400 shows the backend's JSON message, 413/500 get friendly overrides.
- Client enforces 5 MB max per file and 5M characters per pasted primer; keep that limit when touching validation.
- Pasted primers are validated by `cleanAndValidateDNA(seq, 10)` — IUPAC ambiguity codes accepted, minimum 10 bases; validation messages must stay in sync with that behavior. Primer *files* get the same validation via `validatePrimerFile`.
- Active primer mode (`isPrimerFileMode`) determines whether the file input or text input is read (`pF` may be a `File` or string — guard file checks with `instanceof File`).
- "Try demo data" button fetches from `public/demo/` using the base path — keep those files in sync if demo assets move. In batch mode it loads `public/demo/batch/`, whose files are named like the examples in the page, and fills in the matching reference.
- Settings (`mottCutoff`, `qPhred`, `secPeak`) persist in localStorage under key `sangeranalyst-settings`; values are clamped to input min/max on load.

## Result state and validation

`runstate.js` binds immutable request snapshots to completed outputs. Any analysis input change makes exports stale until rerun. Input controls are locked during async validation, analysis, and demo loading. Keep raw reports separate from displayed FASTA so exports remain unchanged. Primer normalization in `sequtils.js` matches the API: exactly one FASTA record or raw IUPAC DNA, 10–5M bases, no digits. Ambiguous dropped pairs require explicit slot assignment. Browser regression checks run with `npm run test:browser`; local API smoke uses `SANGER_INTEGRATION=1`.

Primer trimmed results show full read coverage and separate labelled primer-binding rows on one full-merge axis, with a Primer colour key, the retained consensus, and gapped primer alignments. Place each primer row beside the read with the most non-gap coverage of its binding site; ties use the opposite template strand. Saturated bar colours and light annotation colours preserve contrast, and NNNN has a matching colour swatch. The cropped read alignment reflows into 60-column blocks while retaining oriented-read coordinates and genuine single-read terminal gaps. Reverse primer alignment uses its reverse complement; alignment bases come from the server's unmasked assembly. Routine trimming commentary stays in text reports. Failed matches, fallback trimming (including an omitted end when one primer is supplied), and scientific warnings stay visible.

Secondary-peak detection is shared outside the output tabs and follows the selected output report, explicitly labelled with that output’s consensus coordinates. Explicit no-peak messages differ from missing report data. Conflict links use each output's report coordinates; primer-trimmed links use verified primer boundaries or a unique exact segment in the full merge and align to the cropped display columns. Read-coverage maps in Full merge and High confidence use full-merge coordinates and a solid total-length dimension. All maps mark the selected consensus span with red boundaries and grey excluded regions, and label the retained row Consensus. Bars annotate server-alignment mismatches, consensus IUPAC mixed bases, internal gaps, and uncalled bases. White gaps appear only on the read containing the gap, not on its partner or the consensus; excluded regions use a light transparent grey overlay. Single-read overhangs are not internal-gap markers. Rejected overlap never receives retained markers. Use the API summary orientation for reverse trace navigation: legacy report labels always say reverse complement, including raw-oriented reads. Keep input chromatograms and secondary-peak markers available.

## Batch mode

One request runs at a time. A finished sample keeps its result, its inputs, and its manual edits, and `isCurrent` compares those inputs with the page. Changed primers, settings, or read ranges make results out of date and block the ZIP until the samples run again or the inputs change back. An unreachable server pauses the run without marking samples as failed. Ask before an action discards manual edits.

Pairing in `batch.js` is conservative, because a wrong pair is worse than a missing one. A pair needs exactly one forward and one reverse file with the same sample key across the whole list. `1` and `2` are never read directions, and `1F` is a sample number unless the positions fit a primer pair such as `27F` and `1492R`. Weaker name matches carry a note to check both files.

Combined FASTAs hold validated assemblies and single reads. A pair that failed the overlap check appears only in files and folders whose names start with `overlap-not-validated`. A sample whose request got no answer runs last next time, so it cannot hold up the others.

## Reference alignment

The page calls this **Align to a reference** and reports the identity and the variants. `compareToReference` runs entirely in the browser and never changes a result. It compares the FASTA exactly as exported, including manual edits. Rows and differences follow the direction of the reference. Insertions and deletions follow the HGVS 3′ rule. Substitutions, insertions, and deletions are variants (`isVariant`). Changes side by side are one variant, as in HGVS: `mnv` or `indel`, with the single changes in `parts`. The page calls a substitution **SNV**. Mixed bases and `N` are listed or counted separately and do not change the identity. Every base of a gap does, as in BLAST. A match must beat chance by the limits at the top of `reference.js`. In a batch, `compareSample` uses the Full merge or the primary calls of a single read, because the High confidence part would hide a change outside the overlap.
