# Plan: DeepTMHMM2 topology in the Shiny app (shinyapps.io) via BioLib

Status: implemented (`scripts/topology_remote.py`, `run_topology`, default task, transit-peptide and
reentrant masks). Not yet checked in a browser or on shinyapps.io. Local counterpart:
`docs/DEEPTMHMM2_RECOMPUTE_PLAN.md` (plan only, gitignored).

## Context

`DTU/DeepTMHMM2:0.0.18` on BioLib runs anonymously through `pybiolib` (about 30-40 s for 3
sequences). Tested on worm proteins: frh-1 transit peptide 1-15, fdx-2 transit peptide 1-38,
nlg-1 signal 1-17 plus TM helix 688-710.

**Quirk**: the output-directory argument must be `results`. Any other name returns a bundled
CLV3_ARATH example (cause: `biolib/make_report.py` in the app repo reads `results/predictions.json`
and the Dockerfile pre-runs the sample into `results`). Verified: `out`, `biolib_results`, `.`,
`output` all return the example; `results` returns real files (`TMRs.gff3`, `predictions.json`,
`membrane_types.tsv`, `predicted_topologies.3line`).

BioLib terms (checked): API use is permitted; Appendix I bans "excessive automated bulk activity".
Quota and pricing could not be read. The TargetP and DeepLoc apps do not exist on BioLib.

Decisions: transit peptide is a hard mask like signal; topology becomes a default task; rows keep
source `"DeepTMHMM"`; always `--simplify-io`.

## Changes

- **New `scripts/topology_remote.py`** (mode `"remote"`; `topology.py`'s docstring anticipates
  it). `main(fasta_in, email, workingdir, clients_folder, outputfile, report, job_id_cb,
  resume_job_ids)`, same signature as every backend.
  - Lazy `import biolib`; temp dir per call; write FASTA; submit
    `biolib.load(app).cli(args="in.fa results --simplify-io", blocking=False)`; `job_id_cb(0, id)`;
    poll to a wall-clock deadline; `save_files`; parse `results/TMRs.gff3` into rows
    `("DeepTMHMM", start, stop, region)`; write `outputfile`.
  - No `os.chdir` (process-global, unsafe across Shiny sessions). Verify first whether pybiolib
    uploads an absolute-path argument; if not, run the submit in a short subprocess with
    `cwd=tmpdir`.
  - Resume: re-attach to `resume_job_ids` if pybiolib supports it (verify), else resubmit.
  - Sanity check: reject results whose ids do not match the input (guards the example-report
    failure mode). On failure raise; never write an empty file (empty means "predicted, none").
  - Sidecar `{output}.meta.json`: app id and version, protein `type`, `membrane_types`.
- `scripts/deeptmhmm_runner.py`: `parse_tmrs_gff3_v2` (stdlib only) and extended `_KNOWN_REGIONS`
  (`transit_peptide`, `reentrant`, `interfacial`).
- `scripts/task_runners.py`: add `run_topology` (pattern of `run_domains`) and register
  `"topology"` in `TASK_RUNNERS`. Currently the app cannot run topology at all.
- `task_definitions.json`: add `{ "label": "TOPOLOGY", "type": "topology", "args": {} }` to
  `default_tasks`; update `topology.py` docstring ("opt-in" no longer true).
- `batch.config.json` (uncommitted edits present; touch only these keys): `backends.topology` to
  `"remote"`; new block `"topology_remote": {"app": "DTU/DeepTMHMM2:0.0.18", "args":
  "--simplify-io", "deadline_s": 900, "poll_s": 5}`.
- Optional token: `BIOLIB_TOKEN` env, else gitignored `biolib.local.json` bundled in the deploy
  (pattern of `ucsc.local.json`). Anonymous by default.
- `requirements.txt`: `pybiolib==1.4.708`. The PyPI wheel declares no dependencies, so
  `requests` / `urllib3` stay untouched (the bioconda recipe would downgrade them).
- **Transit peptide hard mask** (word `transit_peptide`; the substring match does not hit
  "Transit peptide"):
  - `scores.config.json` `in_membrane_or_cleaved.include_descriptions` += `"transit_peptide"`
  - `utils/scoring.py` `_HARD_MASK_TOPOLOGY_GROUPS` signal group += `"transit_peptide"`
  - `modules/results_server.py` `_TOPOLOGY_DEFAULT_OFF`, `_SIGNAL_LABELS`, `_SIGNAL_LIFT`
    += `"transit_peptide"`
  - `reentrant` joins the transmembrane group (hard mask, default-off Tag, lifted by the TM switch); `interfacial` stays annotate-only.
- Setup UI: one-line notice that the sequence is sent to BioLib (DTU).
- Docs: CONFIG.md (`topology_remote`), INSTALL.md (pybiolib), CLAUDE.md External services.

## Reused

`providers.resolve`, `deeptmhmm_runner` dedupe / fan-out, `progress.report`, the `http_retry`
deadline pattern, `ebi_rest.indexed_job_id_cb` style for job ids, `ucsc.local.json` token pattern.

## Verification

1. CLI: `python scripts/topology.py -f <frh-1.fa> --dir <tmp> --output <out>` (and fdx-2, nlg-1)
   with the remote backend: TP 1-15, TP 1-38, SP 1-17 + TMhelix 688-710 + inside/outside.
2. A protein over 1022 aa and a 3-protein batch: completes, ids match.
3. Rescore frh-1 / fdx-2: N-terminal residues masked; the batch "Signal / transit peptide"
   switch lifts the mask.
4. Regression: `{run}_reagents.tsv` byte-identical with and without the topology task.
5. App startup log shows no `ShinyDeprecationWarning`; browser check requested from the user.
6. `./deploy.sh --manifest`: pybiolib in requirements, local-only plan doc absent.
7. Stored database `tag_sites` differ from app-computed ones until the recompute plan's database
   step re-runs `scores`; expected.

No tests written unless approved.

## Risks and open questions

- Shared anonymous quota under public traffic; the default-task choice adds one job per new run.
  Mitigations: sequence-hash cache, per-session rate limit, fail-soft task.
- Latency of 30-60 s or more per run, longer when BioLib queues.
- The app is a 0.0.x build; pin the version and re-verify on each bump.
- Sequences leave the app for BioLib / AWS / Azure (terms Appendix II); user-facing notice needed.
