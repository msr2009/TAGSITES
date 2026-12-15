"""
topology_remote.py

Remote backend for the topology task: DeepTMHMM2 on BioLib (DTU/DeepTMHMM2), reached through
pybiolib. Predicts signal peptides, mitochondrial / chloroplast transit peptides, TM helices and
inside/outside regions. Rows are (source, start, stop, description) with source "DeepTMHMM2"
(the exact tool, scripts/topology_labels.py) and
DeepTMHMM2's own region words (run with --simplify-io: inside/outside, signal, TMhelix,
transit_peptide, ...), the same shape the local backends write.

BioLib quirk: DeepTMHMM2 returns its real files only when the output directory argument is
"results"; any other name returns a bundled CLV3_ARATH example report. The returned ids are
checked against the query for that reason.

Settings live in the batch config's "topology_remote" block (app, args, deadline_s, poll_s).
Jobs run anonymously unless BIOLIB_TOKEN or biolib.local.json ({"token": ...}) is present.
"""

import json
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from deeptmhmm_runner import parse_tmrs_gff3_v2
from progress import report as _report, resolve_reporter, timed_poll_adapter
from providers import _load_config
from site_selection_util import read_fasta
from topology_labels import source_for_model

_QUERY_ID = "query"
_OUTPUT_DIR = "results"  # the only output directory name BioLib's DeepTMHMM2 exports
_DEFAULTS = {"app": "DTU/DeepTMHMM2:0.0.18", "args": ["--simplify-io"],
             "deadline_s": 900, "poll_s": 5}


def _settings():
    """Merge the config's topology_remote block over the built-in defaults."""
    cfg = dict(_DEFAULTS)
    cfg.update(_load_config().get("topology_remote", {}))
    return cfg


def _login(biolib):
    """Authenticate with BIOLIB_TOKEN or biolib.local.json when present; else stay anonymous."""
    token = os.environ.get("BIOLIB_TOKEN", "")
    local = Path(__file__).parent.parent / "biolib.local.json"
    if not token and local.exists():
        token = json.loads(local.read_text()).get("token", "")
    if token:
        biolib.set_api_token(token)


def _submit(biolib, cfg, fasta_path, job_id_cb):
    """Start one BioLib job without blocking and report its id."""
    # BioLib uploads any argument that names an existing file or directory in the process cwd,
    # so a stray ./results directory would be sent along with the job
    if os.path.exists(_OUTPUT_DIR):
        raise RuntimeError(f"./{_OUTPUT_DIR} exists in the working directory; BioLib would "
                           "upload it with the job. Run from a directory without it.")
    args = [str(fasta_path), _OUTPUT_DIR] + list(cfg["args"])
    job = biolib.load(cfg["app"]).cli(args=args, blocking=False)
    # an anonymous job can only be re-opened with its own token, so both are saved
    if job_id_cb:
        job_id_cb(0, f"{job.id}|{job.token}")
    return job


def _attach(biolib, resume_job_ids):
    """Re-attach to a job id saved by an earlier attempt, or None when it cannot be reached."""
    saved = (resume_job_ids or [None])[0]
    if not saved:
        return None
    job_id, _, token = saved.partition("|")
    try:
        return biolib.get_job(job_id, job_token=token or None)
    except Exception:
        return None


def _wait(job, cfg, reporter):
    """Poll until the job ends, reporting state changes, within a wall-clock deadline."""
    start = time.monotonic()
    # status line on each state change, then "still ..." with elapsed seconds every 30 s
    poll_cb = timed_poll_adapter(reporter, stage="topology_remote")
    while not job.is_finished():
        # a socket timeout is not a deadline, so the budget is checked here
        if time.monotonic() - start > cfg["deadline_s"]:
            raise TimeoutError(f"BioLib job {job.id} not finished after {cfg['deadline_s']} s")
        poll_cb(job.id, job.get_status())
        time.sleep(cfg["poll_s"])
    if job.get_exit_code() != 0:
        tail = job.get_stderr().decode(errors="replace")[-1500:]
        raise RuntimeError(f"BioLib job {job.id} failed (exit {job.get_exit_code()}): {tail}")


def _run_job(biolib, cfg, seq, job_id_cb, resume_job_ids, reporter, tmp):
    """Submit (or re-attach), wait, and download; return the directory holding the result files."""
    job = _attach(biolib, resume_job_ids)
    if job is None:
        fasta_path = Path(tmp) / "query.fasta"
        fasta_path.write_text(f">{_QUERY_ID}\n{seq}\n")
        _report(reporter, f"Submitting to BioLib ({cfg['app']}).", stage="topology_remote")
        job = _submit(biolib, cfg, fasta_path, job_id_cb)
    _wait(job, cfg, reporter)
    out_dir = Path(tmp) / "res"
    job.save_files(str(out_dir))
    return out_dir


def _read_type(out_dir):
    """Protein type and membrane types from predictions.json ({} when absent or unreadable)."""
    path = out_dir / "predictions.json"
    try:
        entry = json.loads(path.read_text())[0]
    except (OSError, ValueError, IndexError, KeyError):
        return {}
    return {"type": entry.get("type"), "membrane_types": entry.get("membrane_types", [])}


def main(fasta_in, email, workingdir, clients_folder, outputfile, report=None,
         job_id_cb=None, resume_job_ids=None):
    """Write fasta_in's DeepTMHMM2 topology rows to outputfile; raise rather than write nothing."""
    reporter = resolve_reporter(report)
    seq_name, seq = read_fasta(fasta_in)
    cfg = _settings()
    import biolib  # lazy: only machines that use this backend need pybiolib

    _login(biolib)
    tmp = tempfile.mkdtemp(prefix="topology_remote_")
    try:
        out_dir = _run_job(biolib, cfg, str(seq), job_id_cb, resume_job_ids, reporter, tmp)
        gff3 = out_dir / "TMRs.gff3"
        parsed = parse_tmrs_gff3_v2(gff3) if gff3.exists() else {}
        regions = parsed.get(_QUERY_ID)
        # a real result always has at least one segment; the example report has another id
        if not regions:
            raise RuntimeError(f"BioLib returned no prediction for the query (ids: "
                               f"{sorted(parsed) or 'none'}); not writing an empty result.")
        meta = _read_type(out_dir)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    with open(outputfile, "w") as f_out:
        for region, start, stop in regions:
            print("\t".join((source_for_model("v2"), str(start), str(stop), region)),
                  file=f_out)
    # tool / version: the label and version the Results panes show (utils.results.source_versions)
    meta.update({"app": cfg["app"], "sequence": seq_name, "tool": source_for_model("v2"),
                 "version": cfg["app"].rsplit(":", 1)[-1]})
    with open(f"{outputfile}.meta.json", "w") as f_meta:
        json.dump(meta, f_meta)

    shown = ", ".join(sorted({r[0] for r in regions}))
    _report(reporter, f"Found {len(regions)} topology region(s) for {seq_name}: {shown}",
            stage="done")


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description="DeepTMHMM2 topology via BioLib")
    parser.add_argument("-f", "--fasta", dest="FASTA_IN", required=True,
                        help="name of fasta file containing seq.")
    parser.add_argument("--output", dest="OUTPUT", required=True, help="output file name")
    args, _ = parser.parse_known_args()
    main(args.FASTA_IN, "", ".", "scripts/", args.OUTPUT)
