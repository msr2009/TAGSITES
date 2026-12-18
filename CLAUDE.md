# TAGSITES

A Shiny-based web application for identifying functional sites in protein sequences to guide protein tagging and CRISPR reagent design.

## What it does

Given a protein sequence (FASTA or PDB), the app runs a configurable analysis pipeline:
- **BLAST**: finds orthologs across selected organisms to compute conservation
- **pLDDT**: extracts AlphaFold2 confidence scores and solvent-accessible surface area (SASA) from PDB structures
- **Modifications**: identifies PTM sites (phosphorylation, ubiquitination, etc.) using regex patterns
- **Domains**: calls the EBI InterPro API to annotate protein domains
- **Scores**: computes sliding-window amino acid property scores (hydrophobicity, etc.)

Results are visualized as interactive Plotly plots. Users can then design CRISPR guides targeting selected sites.

## Running the app

```bash
conda activate tagsites
python app_modular.py
python app_batch.py      # batch review app (local only, port 8001; see below)
```

## Project layout

```
app_modular.py          # main Shiny entry point
server.py / ui.py       # top-level Shiny orchestrators
app_batch.py            # batch review app entry point (server_batch.py / ui_batch.py)
config.py               # species taxonomy, result type config, JSON defaults
task_definitions.json   # task registry: script-to-task mappings, params, and the
                         # auto-applied default_tasks set (see below)

modules/                # Shiny UI + server components
  setup_ui.py / setup_server.py       # analysis configuration, file upload, task params
  progress_ui.py / progress_server.py # job progress display
  results_ui.py / results_server.py   # plot rendering, alignment visualization
  reagents_ui.py / reagents_server.py # CRISPR reagent design
  batch_setup_* / batch_progress_* / batch_nav_*  # batch app tabs (the batch app reuses
                                      # results_ui/results_server for review)

scripts/                # core analysis executables
  run_tag_sites_from_json.py  # async pipeline orchestrator (main workhorse)
  run_tag_sites.py            # CLI pipeline runner
  blast_orthologs.py          # NCBI BLAST homolog search
  extract_from_pdb.py         # pLDDT + SASA from AlphaFold PDB, plus helix/strand ranges
                              # ({output}.ss.txt, source secondary_structure)
  famsa_align.py              # in-process ortholog alignment (pyfamsa); conservation_remote.py
                              # falls back to an EBI Clustal Omega job when it is missing or raises
  dssp_numpy.py               # DSSP-style 3-state secondary structure from backbone coords:
                              # numpy port of pydssp (MIT), no torch/einops, O(L^2) bits.
                              # 99.4% agreement with AFDB mmCIF's DSSP 4 over 19 models
  regex_sites.py              # PTM site identification
  call_interpro.py            # EBI InterPro domain annotation
  uniprot_features.py         # curated UniProt feature annotation (lipidation, PTMs, binding sites, modified residues,
                              # mutagenesis positions, ...)
  calculate_protein_scores.py # sliding-window property scoring
  site_selection_util.py      # shared library: FASTA/PDB I/O, BLAST API, sequence utils
  existing_AF_model.py        # search AFDB for existing predictions
  topology_labels.py          # topology row source = the exact predictor ("DeepTMHMM" for 1.0,
                              # "DeepTMHMM2" for BioLib / local v2); relabels pre-split rows
                              # on read from the provenance (.meta.json, cache/db _meta.json)
  uniprot_api.py               # shared UniProt REST helpers (checksum lookup, entry fetch,
                              # resolve_accession: the one protein -> accession resolver)
  http_retry.py               # shared bounded-retry + wall-clock-deadline wrapper around
                              # requests; used by ebi_rest.py and the genomic-fetch clients
  ebi_health.py               # ~1 s EBI probe (GET /parameters + empty POST /run, no job
                              # created) -> ok/slow/degraded/blocked/down; CLI exits 1 when
                              # unusable. App banner off unless TAGSITES_EBI_BANNER=1.
                              # EBI answers "temporarily blocked" to placeholder emails
                              # (example.org/.com): the POST runs only with a real email
                              # (Setup's Email field, else TAGSITES_EBI_PROBE_EMAIL / --email),
                              # cached per email
  fetch_genomic_sequence.py   # genomic-sequence auto-fetch: ncbi_rest.py -> ucsc_rest.py ->
                              # ensembl_rest.py, first success wins (ensembl.config.json sources)
  cds_check.py                # gene-model gate: translates the model's CDS and compares it to
                              # the input protein (clustered substitutions / long gaps fail, see
                              # below; {run}.reagents.model_check.json for the UI banner)
  gene_model.py               # the ONE gene-model step (app + CLI): GenBank exons > UCSC UniProt
                              # alignment > NCBI RefSeq (GFF3 in bulk mode) transcripts > closest
                              # passing candidate > Genewise; writes *_genewise.* files
  ucsc_gene_model.py          # candidate models from UCSC unipAli* tracks by UniProt accession
  ncbi_gene_model.py          # candidate models from every NCBI RefSeq transcript (NM_ + XM_) of
                              # the gene: efetch feature-table genomic CDS + Datasets product_report
  ucsc_local.py               # bulk-mode offline copies: UniProt bigBed index, phastCons bigWig
  phastcons_track.py          # per-residue phastCons through the run's own gene model
                              # ({run}.reagents.phastcons.tsv, plotted as a Results track)
  genbank_input.py            # user GenBank (CDS or exon features) used as the gene model in place
                              # of Genewise; writes the same *_genewise.* files, then the same
                              # cds_check gate applies. Sequence-only GenBank falls through to Genewise
  guide_efficiency.py         # RS3 on-target guide scoring (optional; fails soft)
  genbank_export.py           # annotated GenBank (.gb) records for ApE/SnapGene —
                              # two per selected guide, each spanning the WHOLE
                              # genomic region: the WT locus and the same region
                              # carrying the knock-in. Always included in the
                              # reagents download ZIP
  design_guides_across_region.py  # standalone CLI guide finder — NOT used by the app
                                  # (the app uses crispr_util.find_guides via
                                  #  design_tag_reagents.py); its off-target code
                                  #  needs a local blastdb + bedtools and is legacy
                                  #  and unwired — the live screen is the three
                                  #  offtarget_*.py modules below
  offtarget_screen.py         # network-free core of the off-target / primer screen:
                              # classification, post-filter, window scoring,
                              # amplicon prediction. No backend touches it
  offtarget_blat.py           # Screen A via the UCSC REST BLAT endpoint (seconds).
                              # Needs an API key — see offtarget.config.json's blat
                              # block and ucsc.local.json
  offtarget_remote.py         # Screen A via EBI blastn (minutes) plus Screen B, the
                              # concatenated spacer query. Screen B cannot move to
                              # BLAT: a 20 nt query with mismatches is below its
                              # tiling floor
  offtarget_local.py          # Screens A and B plus a genome-wide genotyping-primer
                              # screen on a local BLAST+ database (seconds). Used when
                              # batch.config.json's backends.offtarget_region is "local"
                              # AND blastn + the database exist, else the choice falls
                              # back to BLAT/EBI, so the deployed app (no BLAST+) is
                              # unchanged. Build the database with
                              # `python scripts/reference_data.py --only blastdb`

  reagent_bundle.py           # the reagent download (HA / guide / oligo / SapTrap / genotyping
                              # TSVs + GenBank) for chosen sites, no Shiny; used by the Reagents
                              # tab and the batch app. CLI --run_json --sites --insert
  batch_state.py              # batch app: {batch}.batch.json (settings, per-protein status,
                              # sites, guides); atomic saves, checkpoints. settings carry one or
                              # more reagent sets (reagent_sets(): a repair type with its own
                              # inserts and arm length, plus `primers` for an amplicon set —
                              # the user's own PCR pair per insert); a pre-sets batch's flat
                              # repair_type/inserts/arm_length keys read as a single set
  batch_inputs.py             # batch app: protein list -> database products (gene, accession,
                              # WB id, FASTA), default product per gene, duplicates
  batch_prepare.py            # batch app: export run folders (no arms), EBI runs for misses,
                              # preload the Results cache, alignment PDFs in a subprocess
  batch_output.py             # batch app: reagent ZIP of accepted proteins + combined TSVs,
                              # one folder and one combined set per reagent set (flat for one)
  batch_bundle.py             # batch app: the whole batch as one ZIP (batch JSON + one
                              # single-app run bundle per protein); pack / unpack
  proteome_run.py             # batch driver: runs the analysis tasks for every protein of
                              # the proteome (one folder per protein, _status.jsonl)
  build_proteome_db.py        # consolidates a proteome_run into ONE SQLite file (proteins,
                              # features, per-residue tracks, reagents; NOT tag-site scores).
                              # Run --estimate first: it samples, measures and projects
                              # the size and run time; a full build needs --yes
  proteome_db.py              # read-only lookup over that file: find_protein(), get_*(),
                              # get_scores() (computed on demand, see below),
                              # query(), regenerate_arms(), match_sequence() (exact sequence ->
                              # protein via an in-memory CRC64 index); CLI `lookup <name>` /
                              # `sql` / `export <name> <dir>`
  proteome_export.py          # writes one database protein as an ordinary run folder (run.json,
                              # track files, reagents TSV with regenerated arms) so every app
                              # loader works unchanged; used by Setup's precomputed-results card

docs/                       # README.md routes to one guide per task
  INSTALL.md                # environment, version pins, keys, updating
  CONFIG.md                 # TAGSITES_BATCH_CONFIG, config blocks, which file each caller reads
  LOCAL_SETUP.md            # single-protein app with all analyses local
  LOCAL_DATABASE.md         # obtain a proteome database; main app's precomputed-results card
  BATCH_APP.md              # batch review app, step by step
  BUILD_LOCAL_DATABASE.md   # build proteome.sqlite3 for an organism
  CLI.md                    # running the pipeline without Shiny
  DATA_MODEL.md             # developer: file types, adding a task
  GNOMAD_CONSTRAINT_SPEC.md  # feasibility spec: gnomAD constraint track via Alliance orthologs
batch.config.example.json   # tracked template for a machine-local config (copy to
                            # batch.config.local.json, fill @DATA_DIR@)

utils/
  results.py    # load JSON output → DataFrames; Plotly + matplotlib visualization
  helpers.py    # taxonomy loading, Shiny reactive state helpers

tables/
  modification_sites.txt           # regex patterns for PTM sites
  hydrophobicity_kyte-doolittle.tsv # amino acid property scores

params/
  worm_default.json   # example saved analyses preset (C. elegans) — not auto-loaded
  *.json              # user-saved parameter presets
```

**Off-target backend order**: `design_tag_reagents._region_backend` tries local BLAST+,
then UCSC BLAT, then EBI. Screen B and the primer screen run locally only when Screen A did,
because the intended-locus exclusion is keyed on Screen A's self spans (chromosome names,
not ENA accessions). Local-screen knobs live in `offtarget.config.json`'s `local` block.
Recall of the local spacer screen was measured at 100% (123 planted sites, 1-3 mismatches
in positions 1-15) only with `local.spacer_evalue` >= 1e5: blastn drops a 3-mismatch 20 nt
site at the shared `blast.evalue_spacer` of 1000.

**Proteome database**: `scripts/build_proteome_db.py` builds `proteome.sqlite3` in stages
(`ingest`, `scores`, `reagents`); `scripts/proteome_db.py` reads it (`lookup trxr-1`).
Always `--estimate` first (disk is limited): it measures a sample with SQLite's dbstat and
projects size and time. The file is assembled on LOCAL disk and copied out, since SQLite
locking is unreliable on the network volume. A task's file is ingested only if its last
status is `ok`. `proteins.sequence` is the sequence the batch analysed (the folder's `.fa`),
flagged by `sequence_differs` where it differs from `local_store` (28 proteins). Reagent tables never store the ~1 kb arms; `regenerate_arms()` rebuilds them
from the genome and was verified byte-identical to the reagent TSV. The reagent stage needs
`TAGSITES_BATCH_CONFIG=batch.config.local.json` (local genewise backend) and is resumable.
Knobs live in `batch.config.json`'s `proteome_db` block.

**One sequence, several UniProt accessions**: UniProt often keeps an identical sequence under
two entries, and accession-keyed services may know only one (unc-25: the proteome lists
Q7K7A3, AFDB models only G5EDB7). `local_store.py --build-aliases` indexes every proteome
entry and every AFDB tarball model by sequence (`sequence_aliases`; rebuilt after
`reference_data.py --only afdb`); `uniprot_api.sequence_aliases()` returns them (local index,
then UniProt's checksum search). `structure_bulk.py` tries the aliases after the protein's own
accession (local files before AFDB fetches, and records the model's accession in the
`{run}.uniprot_accession.txt` sidecar); remote `ucsc_gene_model` tries them when the resolved
accession has no unipAli alignment. `structure_remote.py` already tried every checksum match.
The database copies the table (`sequence_aliases`, keyed by `proteins.crc64`), sets
`structure_source = 'afdb:ACC'` for a model from another entry, `find_protein` matches an
alias accession, and the Setup card lists "also ACC".

**Precomputed results in the app**: with `proteome_db.app_match` true in `batch.config.json`
and the SQLite file present, Setup looks the loaded sequence (UniProt hit, upload or paste) up
by exact match and offers "Load precomputed results". The load runs `proteome_export`:
`prepare_run` writes `{rn}.run.json` (`global.source = "proteome_db"`) at once, then a
background thread runs `export_analysis` and `export_reagents` (3-10 s, mostly arm
regeneration from the local genome). The Progress tab shows those as two tasks, Analyses and
Reagents (`Analyses_db` / `Reagents_db` in `{rn}.status.json`), with Run disabled; Results and
Reagents refresh from the usual status poll as each finishes. Exported files reflect the
database, so a track the batch never ingested (e.g. modifications whose task was not `ok`) is
absent. The deployed app has no database file, so the card never appears there.

**Tag-site scores are never stored in the database** (dropped 2026-12-09, with
`score_configs`). A stored copy went stale on every `scores.config.json` change: the rows then
in the file were built with config `cdde7249a494` and differed from the app's scores on 94.5% of
residues in a random sample of 81 proteins. `proteome_db.get_scores(pid)` computes them on
demand. It exports the protein to a temp dir (`proteome_export`) and runs `score_tag_sites`, so
the result equals what the app computes on load. It is deterministic: the same database,
config and environment give identical frames across processes and `PYTHONHASHSEED` (checked on 80
proteins). `df.attrs` carries `config_hash` and `db`. It takes ~0.1 s per protein without
reagents and 1-5 s with them (the default, as in the app). `--update` drops the retired tables
and VACUUMs. The `scores` stage keeps its CLI name and now only loads `curated_sites` and
`wormtagdb`.

**Batch review app** (`app_batch.py`, local only): Setup resolves a pasted/uploaded protein list
against the proteome database (a gene with several products gets a dropdown; default: id equal to
the term, else kind uniprot, then reagents designed, then structure, then longest), Prepare exports
each protein to `{batch_app.batch_dir}/{batch}/{key}/` (an ordinary run folder) and fills the
in-memory Results cache (`utils.results.enable_load_cache`, off in the single app), Review is the
single-protein Results module with `auto_suggest=True` plus `batch_nav` (prev/next, status-coloured
list, per-site guide picker defaulting to the nearest guide, Accept -> Next, Save, Output). Runs with
`batch.config.worm_local.json` (local DB and reference copies; knobs in its `batch_app` block).
Exports skip arms (`export_reagents(with_arms=False)`) and alignment PDFs (rendered afterwards in a
niced subprocess: in-process they hold the GIL and slowed protein switches ~5x); `batch_output`
regenerates arms only for accepted sites (`proteome_export.rows_with_arms`). Measured on 10 worm
proteins: Prepare ~10 s (mostly one-time imports + 2 s genome load), protein switch 25-500 ms.
Setup's site filters (suggested sites per protein, default 2; position masks: no N-term, no C-term,
guide cut within N bp; annotation masks: constitutive only, signal / transit peptide (on),
transmembrane (on), inside (cytosolic) and outside (lumenal / extracellular) topology (both off), Pfam domains, every UniProt_site annotation) are batch defaults of switches in
Review's Rescoring panel (`results_server(site_filters=...)`); they mask suggestions only. There the
signal / TM switches replace the topology matrix's signal / TMhelix rows and, when off, also lift the
hard `in_membrane_or_cleaved` mask (`scoring.lift_hard_masks`). Setup panel 0 shows the database in
use (`proteome_db.describe`) and switches it for the process (`proteome_db.set_default_path`); a batch
records its database in `settings.proteome_db` and reopening it switches back. A batch saves/loads as one ZIP (`batch_bundle`): each protein is an ordinary
single-app bundle, minus the arm-less reagents TSV for database proteins (the single app then
recomputes reagents, ~9 s; the batch app re-exports the TSV from the database). The manifest is
`BATCH_MANIFEST.json` so the single app never takes the batch ZIP for a run bundle.
Batch reagent names are `{gene}_{uniprot}_{aa}{res}_{tag}` (`reagent_bundle.batch_names`; the
product id alone when there is no gene); the single app's names are unchanged
(`single_names`). Statuses: pending -> ready -> in_progress (opened) -> accepted; editing an
accepted protein returns it to in_progress. Skip (red, next to Accept) marks a protein `skipped`
(red italic in the list, listed in `{batch}.skipped.txt` beside the batch file, rewritten on each
save) and moves on; Unskip restores the earlier status; skipped proteins never reach Output. Review recomputes the suggested sites every time a protein that is not
accepted is opened (saved `selected_sites` are ignored); only accepted proteins keep their sites
(`results_server(kept_sites=...)`).

**DeepTMHMM2 recompute on the Linux GPU host** (RTX 3090, repo at
`/mnt/PUFFERFISH/mattrich/TAGSITES`): read `docs/DEEPTMHMM2_GPU_RUNBOOK.md` (local-only) before
running anything; `scripts/deeptmhmm2_gpu.sh` drives it, with stops after `estimate` and
`benchmark`. Background: `docs/DEEPTMHMM2_RECOMPUTE_PLAN.md`.

## Dual-use constraint: Shiny app + standalone CLI

**All scripts in `scripts/` must remain runnable from the command line independently of the Shiny app.** When refactoring script internals, never change argparse interfaces, CLI flag names, or `__main__` entry points. Only internal implementation may change (e.g. swapping a subprocess call for an in-process function call). The Shiny app calls script `main()` functions directly via `scripts/task_runners.py`; the CLI calls the same scripts as subprocesses via `scripts/run_tag_sites_from_json.py`. Both paths must produce identical outputs.

## Key design patterns

**Configuration-driven pipeline**: `task_definitions.json` defines which scripts map to which analyses and their default parameters. Its `sources` block is the only place a range-row source key (`Pfam`, `DeepTMHMM2`, ...) is given a label, colour, panel row, paint priority or group; `track_labels` / `fixed_tracks` name continuous tracks. Scripts write the key, the app never spells out a label, and the version shown in hover / legends comes from the task's `{output}.meta.json` (`tool`, `version`). See docs/DATA_MODEL.md. The `default_tasks` block lists the analyses auto-added to a new session (e.g. a BROAD blast searching all species) — entries can set `requires_organism: true` to be added only once a species is selected, and `taxid_from_rank` (e.g. `"order"`) to auto-fill their `taxid` from that rank in the selected organism's lineage. `config.py` defines available species (with NCBI taxonomy IDs) and which result types are continuous vs. range-based.
**Shiny reactive state**: analysis parameters are stored in a shared reactive dict (`shared_dict`) passed between modules. `utils/helpers.py:update_shared_dict()` handles updates.
**Async job submission**: `run_tag_sites_from_json.py` spawns analysis scripts as subprocesses and polls for completion, enabling parallel execution of independent analyses.
**Amplicon primers are auto-designed, or supplied**: `design_pcr_primers` pins each binding
region to a template end and lets primer3 pick only its length (Tm target ±8, hairpin / GC
clamp). When primer3 returns nothing for *either* side, both fall back to
`_tm_growth_bind_regions`, a loop that grows from 12 nt until Biopython's `Tm_NN` reaches the
target — no length floor and no hairpin check, which is why a GC-rich template can yield a
17-mer that amplifies badly (attL::mStayGold::attR: ends 82% GC, every candidate ≥18 nt above
the 68 °C ceiling, `fwd GGGGTGCCAGGGCGTGC`). The notes column of `_oligos.tsv` records
`fallback=True` when that happened. Because an anchored design cannot always win, both apps
take the user's own pair instead: the Reagents tab's amplicon **Advanced** tab, and per insert
in a batch reagent set (`primers`, applied by `reagent_bundle.supplied_primer_opts`). A
supplied pair is checked against that template (`check_primer_binding`: 3'-anchored match,
strand, mismatch budget, ≥15 nt, binding Tm, 5' overhang, tag bases the amplicon omits);
`reagent_bundle.primer_report` renders the verdict for both apps so they cannot drift. A pair
that fails blocks — at batch Setup, before the review, and again in `oligos_tsv`.

**Scoring never withholds reagents**: guide and site scores (RS3, isoform/topology
restrictions, conservation) are display-and-ranking signals only. They must never filter a
guide or site out of the reagent design UI — annotate instead, so the user always sees every
option and decides. Guides are ordered by distance from cut to insertion site; RS3 rides
along as a badge and never participates in selection or sorting. A regression check for this
is that the pre-existing columns of `{run}_reagents.tsv` are byte-identical with and without
`rs3` installed. This rule has no exceptions. RS3 was briefly a term in the within-region pick
below and was removed: over 300 worm proteins it moved the cut distance not at all (median
3.0 bp, 73.1% within 5 bp at every weight tried) and the chosen guide's RS3 median only
0.657 → 0.689, which is not worth an exception to the rule.

**Termini are judged on their own three-tier ladder**: the per-residue score was built for
internal sites and does not describe a terminus — the features predicting C-terminal failure and
internal mislocalization are uncorrelated (rho 0.028 over 35 features), and the motifs that matter
at an end (PTS1, H/KDEL, KKXX, CAAX) are properties of the protein, not of a residue.
`utils/scoring.assess_terminus` returns one of three tiers with human-readable reasons: **masked**
(a curated UniProt feature in the terminal window, or the position already masked by a scoring
criterion), **putative** (a regex motif from `tables/modification_sites.txt` fired with no curated
annotation behind it, or a configured `track_rule` fired), or **ok**. The split exists because
motif precision varies hugely — measured against UniProt's own terminal annotations in yeast,
H/KDEL is 100% precise but CAAX is 38.6%, PTS1 20.0% and RAB prenylation 9.1% — so a motif hit is
a suspicion, not a curated call. Everything is tunable in `scores.config.json`'s `terminus` block;
`warn_tiers` is the single threshold knob (`["masked"]` by default, `["masked", "putative"]` to
warn on everything that is not OK to tag). Note `curated_requires_experimental` should stay false:
97% of worm terminal blocking annotations are `(predicted)` rather than PubMed-cited, so enabling
it empties the masked tier for worm.

This is also how the "never withholds reagents" rule is honoured at a terminus. A flagged Add
button is styled as a warning but stays **clickable**: the first click explains why and adds
nothing, a second click tags it anyway. The button is never `disabled` — a disabled button cannot
be clicked twice — and it is never re-rendered from `@render.ui`, because replacing an
`input_action_button`'s DOM rebinds it and resets `input.x()` to 0, breaking the click count. The
greyed/amber state is emitted as a `<style>` block keyed on the namespaced id instead. The armed
state is a token carrying `{run, tier, time}`, so it cannot survive a protein switch in the batch
app, a rescoring change, or `terminus.arm_timeout_s`.

**Conservation gaps are query insertions, credited only with depth**: the conservation scorer
writes -1000 for a query residue whose alignment column is over 75% gaps, i.e. most orthologs
have no residue there, which is where an internal tag is least likely to disrupt anything. The
loaders read -1000 as NaN, which alone would score 0 like a well-conserved residue.
`utils/insertions.py` recovers the ortholog counts from the `.aln` beside the `.jsd` (an
ortholog counts as lacking a residue only inside its own aligned span, so fragments do not
inflate it) and the loader emits `query_insertion` range rows. `low_conservation`'s `insertion`
knobs (`min_absent` 10, `min_absent_fraction` 0.75 in `scores.config.json`) then give such a
residue the full point, so a residue absent from 2 hits earns nothing while HIS3 (79 spanning
orthologs lack residues 28-51) does. No `.aln`, no credit.

**Suggested sites are regions, not points**: the top of a protein's score is a plateau, not a
peak — most top-scoring residues sit where the conservation ramp is clipped, so the score
genuinely cannot rank them (worm median: 10 tied residues in 3 distinct regions; 90th
percentile 56 residues in 14 regions). `utils/scoring.find_regions` groups residues tied at
the best unmasked score **with an identical set of satisfied biological criteria**; masks and
any change of criteria split a region, and reagent-availability criteria
(`site_selection.technical_criteria`) are excluded so a guide appearing never splits one.

That plateau is **jagged**, and short dips in it do not split a region. Two knobs bridge them
for two different reasons. `score_tolerance` (0.5) bridges a dip whose residues satisfy exactly
the same criteria and score a fraction of a point lower on the graded conservation term — 27.4%
of all dips, where the equivalence a region claims is already literally true, so no length limit
applies. `region_gap` (2) bridges a run of at most that many residues that did lose a criterion
(mostly `small_aa_flanked`), which is a real relaxation bought for consolidation: mean regions
6.5 → 4.7, proteins with more than five 36.6% → 27.0%. A masked or zero-scoring residue is never
bridged at any length. Bridged residues are **not members**: they never count towards a region's
width and `pick_in_region` can never choose one. That restriction matters — unrestricted, the
pick lands in a dip in 9.0% of gap-2 regions and moves the offered site a median of 1 residue
onto one that is honestly worse. Ranking regions by summed score was measured and rejected: with
membership tied at the best score the total is identically width × best, so it is a strict no-op
(0.0% of proteins), and counting dips into it only trades a narrow best region for a broad
mediocre one. A `-1` point floor instead of bridging was also rejected (median regions 3 → 20).
`pick_suggested_sites` offers one site per region, widest first, up to `max_sites` — the count
is data-driven and is **never** padded with lower-scoring residues to reach a fixed number
(58% of yeast / 46% of worm proteins have fewer than three regions, so the old fixed 3 was
presenting a worse site as a peer of the best). `pick_in_region` then chooses the residue on
technical grounds only, since every residue there scores the same: guide proximity (ramped,
flat below `cut_near_bp`) and distance from the region edge. All of
it is tunable in `scores.config.json`'s `site_selection` block. The return type is still a
list of 1-based ints, one per region, so nothing downstream needs to know about regions.

**A terminus is suggested first, and in its own quota**: a terminal tag is the ordinary lab
choice when nothing argues against it, but a terminus never ties for the best per-residue
score, so the suggestion machinery could not reach one. `terminus_offers` adds the C end then
the N end ahead of the internal regions, capped by `terminus.suggest_max` rather than by
`site_selection.max_sites` — asking for 3 sites on a protein with two clean ends offers 5.
Only a terminus the ladder does not warn about is offered, so the confirm-twice path is never
bypassed, and an internal region **containing** an offered terminus is dropped rather than
offered beside it. A terminus is committed only with a guide cut within
`terminus.suggest_guide_bp` (10): an internal region can move to a better cut and a terminus
cannot, so without one it is drawn as an outline to click. Each offer carries the `label` its
batch reagent name uses — `r1` for the first internal region, `Nterm` / `Cterm` for an end,
which is named rather than ranked because it was never compared against them.

**Never call a blocking function directly from a Shiny effect**: Shiny's asyncio event
loop serves *every* session, so one slow `requests.get` freezes the whole app — including
its ability to notice a pasted sequence or enable a button. Route remote work through
`modules/setup_server.py:_off_loop()` (`asyncio.to_thread`, plus an optional
`asyncio.wait_for` budget) or `@reactive.extended_task` + `run_in_executor`
(`modules/progress_server.py:293`). Note also that `requests`' `timeout=` is a per-socket
read timeout, not a deadline: a response arriving a byte at a time never trips it at any
setting. `scripts/http_retry.py` enforces a real wall-clock budget. See issue #64.

**Gene model must translate to the input protein**: residue numbers in the reagent table come
from translating the gene model's CDS, so an exon-structure error shifts every downstream site
(DBL-1: Q239 reported as F239). `cds_check.compare_to_query` judges every model source the same
way. A model **fails** on two substitutions closer than 15 residues (a different alternative exon),
a gap run over 3 residues, a substitution within 10 residues of a gap, or either over 2% of the
protein. Isolated substitutions and short gaps **warn**; reagents are still designed and
`residue_index` is renumbered to the input protein via the alignment. A sweep of 150 UniProt
isoforms (38 genes, 6 species) motivated this: all 21 models where UCSC lifted an isoform through
the wrong RefSeq transcript (Sh P08510-1: 4 substitutions, 0.6%) clustered, while real
genome/UniProt differences were isolated (Act5C, mouse Mapt). `cds_check.describe` renders
failures with residue ranges, counts and aligned sequences, plus GenBank upload guidance.
EBI Genewise defaults to flat GT/AG splicing and reads short worm introns as coding sequence;
`genewise_remote.py` sends `splice=model, init=global`.

**One gene model per run** (`scripts/gene_model.py`, called by both run paths): a GenBank with
CDS/exon features wins (each CDS feature is tried; exon features merge into one model, so only
this isoform's). Else every UCSC UniProt alignment of the accession (`ucsc_local.py`'s index in
bulk mode), then every NCBI RefSeq transcript of the gene (`ncbi_gene_model.py`; UniProt GeneID
xref -> Datasets `product_report`; remote only) or every GFF3 transcript at the locus
(`genewise_bulk.evaluate`, bulk mode). An exact translation wins; else the closest candidate that
only warns; else Genewise on the supplied region. Models are never merged. When the protein is
chosen the app previews `gene_model.select_model` (UCSC and NCBI in parallel, ~5-7 s), shows the
verdict in panel 3 and fetches the matching model's window as the region (else the gene by GeneID);
the run repeats the selection. The app saves no reagents task without a region; the CLI still runs
on UCSC/NCBI alone. Anything that combines
two sources (e.g. phastCons placing a model on the assembly) must confirm both translate
identically; `phastcons_track.py` reads the assembly's codons back and writes no track on a
mismatch. NCBI models carry the NC_ accession as chrom (chromAlias maps it). UCSC `/search` does
not work on GenArk hubs (native assemblies only). UCSC's REST wiggle values are byte-quantized;
phastCons is read from the bigWig instead (pyBigWig over HTTP; REST only without pyBigWig). The
accession comes from `uniprot_api.resolve_accession` (global `uniprot_accession`, FASTA header,
`user_{run}.fa`, CRC64, or the `{run}.uniprot_accession.txt` sidecar `structure_remote.py` writes
on an AFDB match).

**Shiny API deprecations**: use `@render.download_button` (paired with `ui.download_button`,
function name == id) and never `@render.download`, which Shiny 1.7 deprecates and warns about
at startup. When adding code, run the app and check the startup log for
`ShinyDeprecationWarning` before committing.

**Alignment rendering**: sequence alignments are pre-rendered as matplotlib SVGs (stored in a dict keyed by alignment name) and displayed statically — this replaced an earlier real-time Plotly approach that was too slow.

## Environment

Key dependencies: `shiny`, `biopython`, `plotly`, `pandas`, `numpy`, `scipy`, `matplotlib`,
`requests`, `primer3-py`, `pyfamsa` (ortholog alignment, pinned 0.5.3.post1 for its
manylinux2014 wheel), `pyhmmer` (local Pfam scanning), `reportlab` (alignment PDFs), and
`rs3` + `lightgbm` (RS3 guide scoring). `diamond`, `mafft` and `pybigwig` are used only by the
batch-mode local backends (pyBigWig also gives full-precision phastCons remotely when present).
`python scripts/reference_data.py --only ucsc` fetches the bulk UCSC files (~170 MB for ce11).
No local bioinformatics binaries are required for the interactive app — BLAST, Genewise and
InterPro run via the EBI REST API; ortholog alignment runs in-process with pyfamsa, with EBI
Clustal Omega only as a fallback.

### ⚠️ Version pinning — read before adding any dependency

**The environment is deliberately held at Python 3.10 with numpy 1.x.** `environment.yml` pins:

| Pin | Why |
|---|---|
| `python=3.10` | required by the caps below |
| `numpy=1.26.*` | `rs3` requires `numpy<=1.26.4` |
| `scikit-learn=1.0.2` | `rs3` requires `scikit-learn<=1.0.2` |
| `lightgbm=3.3.5` | `rs3` requires `lightgbm<=3.3.5` |

The **only** reason for all four is the `rs3` package (Rule Set 3 guide scoring,
`scripts/guide_efficiency.py`). rs3 0.0.18 is the latest release and has not been updated
since Feb 2024. Nothing else in TAGSITES needs these versions — note in particular that
**`scikit-learn` is imported nowhere in this codebase**; it is present only to satisfy
rs3/lightgbm. scikit-learn and lightgbm come from conda-forge rather than pip because the
pinned old versions have no osx-arm64 wheels.

**If a new dependency needs `numpy>=2` or a newer Python, drop RS3 rather than fighting the
pins.** RS3 is designed to fail soft: `guide_efficiency.load_rs3()` catches broad `Exception`,
so with `rs3` absent the pipeline logs "RS3 unavailable", writes blank
`rs3_score`/`rs3_percentile` columns, and leaves every other column untouched. The UI renders
"RS3 —". Reverting costs only the score. See commit 929fe8e for the full rationale and the
evidence behind this tradeoff.

## Deploying to shinyapps.io

```bash
./deploy.sh              # deploy (updates the existing app in place)
./deploy.sh --manifest   # dry run: list what would be bundled, upload nothing
./deploy.sh --force      # deploy even with uncommitted changes in bundled files
```

`deploy.sh` is gitignored (it holds the shinyapps.io account and app id); create it with
`cp deploy-blank.sh deploy.sh` and fill in the values its header lists. Keep the `-x`
exclusions of the two files in sync — in fact everything from `EXCLUDES=(` onward is
identical in both, and should stay that way.

**Always deploy via `deploy.sh`, never a bare `rsconnect deploy`.** `.rscignore` is an
R-only feature that rsconnect-python does not read, so every exclusion lives as a
`-x` flag in that script. A bare deploy bundles ~10 GB (`data/` is 9.7 GB and
`webservice-clients/` another 188 MB); `deploy.sh` brings it to 260 files / 5.0 MB.
`requirements.txt` is the dependency manifest — `environment.yml` is excluded.

**The bundle is built from the working tree, not from HEAD**, so uncommitted edits go
live. The script intersects `git status` with the manifest — the exact bundle file
list — prints any deployed file that differs from the last commit, and stops; `--force`
proceeds anyway. A modified file that `-x` excludes is correctly not reported.

**The deploy stages the tree to local disk first** (`rsync` to a `mktemp -d`, removed on
exit). rsconnect enumerates every file under the source directory and applies `-x` only
afterwards, so deploying straight from this tree walks ~642k files — and over SMB that
was ~10 minutes of stat calls to build a 5 MB bundle, versus ~13 s staged. The
`STAGE_EXCLUDES` list is deliberately coarse and drops only the heavy directories;
`EXCLUDES` still decides what actually ships, so there is no second list to keep in
sync. A directory named in `STAGE_EXCLUDES` must also appear in `EXCLUDES`, never the
other way round.

Remote image build (shinyapps.io running `pip install`) takes ~10–12 min and is
unaffected by any of this — it dominates total deploy time.

Note rsconnect only ignores `__pycache__/` at the top level, so nested ones need
`-x '**/*.pyc'`; the `**/__pycache__/` form silently fails to match.

## External services

- **NCBI BLAST** (via EBI REST API) — `scripts/site_selection_util.py:ncbiblast_call()`
- **EBI InterPro API** — `scripts/call_interpro.py`
- **Genomic auto-fetch** — NCBI Datasets + efetch, then UCSC REST, then Ensembl REST — `scripts/fetch_genomic_sequence.py`
- **UCSC REST + hgdownload** (gene model by UniProt accession, chromAlias, phastCons bigWig) — `scripts/ucsc_gene_model.py`, `scripts/phastcons_track.py`
- **NCBI Datasets + efetch** (every RefSeq transcript's exons/CDS for the gene model) — `scripts/ncbi_gene_model.py`, `scripts/ncbi_rest.py`
- **AlphaFold DB** — `scripts/existing_AF_model.py`
- **UniProt REST** (entry fetch + checksum lookup + batched ortholog sequence fetch, up to 1000 accessions per call via `fetch_fastas`) — `scripts/uniprot_api.py`, used by `scripts/uniprot_features.py`, `scripts/existing_AF_model.py` and `scripts/conservation_remote.py`
- **BioLib** (DeepTMHMM2 topology: signal and transit peptides, TM helices; `pybiolib`, anonymous jobs, app pinned in `topology_remote`) — `scripts/topology_remote.py`. The output directory argument must be `results`: any other name returns a bundled CLV3_ARATH example, so the ids are checked. Jobs take 30 s to several minutes depending on BioLib's queue.
- **UniProt taxonomy** — `uniprot_species.flat.txt` (local flat file, ~1.7MB)
