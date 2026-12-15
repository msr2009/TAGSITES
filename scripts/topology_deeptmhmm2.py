"""
topology_deeptmhmm2.py

Local backend for the topology task (mode "deeptmhmm2"): DeepTMHMM2 through
scripts/deeptmhmm_runner.py's predict_topology_v2, run in its own env as a
subprocess. Predicts signal peptides, mitochondrial / chloroplast transit
peptides, TM helices and inside/outside regions.

Fast path: scripts/build_topology_cache.py --model v2 (driven on the GPU host
by scripts/deeptmhmm2_gpu.sh) already wrote {seq_name}_topology.txt into the v2
cache (deeptmhmm.v2_cache_dir, else {out_dir}/topology_cache_v2); it is copied
through. Slow path (cache miss): predicted on demand on the configured device
and written to both outputfile and the cache. Rows are (source, start, stop,
description) with source "DeepTMHMM2" (scripts/topology_labels.py; cache files written
before the label split say "DeepTMHMM" and are relabelled on copy), the same shape
topology_remote.py and topology_deeptmhmm.py write. {outputfile}.meta.json carries the protein type
and membrane types, as topology_remote.py's does.
"""

import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from build_topology_cache import cache_dir_for
from deeptmhmm_runner import deeptmhmm2_config, predict_topology_v2
from progress import report as _report, resolve_reporter
from reference_data import _load_config as _load_reference_data_config
from site_selection_util import read_fasta
from topology_labels import relabel_legacy, source_for_model


def _cache_paths(seq_name):
    """(topology file, type file) for a sequence in the v2 cache."""
    cache_dir = cache_dir_for(_load_reference_data_config(), "v2")
    cache_dir.mkdir(parents=True, exist_ok=True)
    return cache_dir / f"{seq_name}_topology.txt", cache_dir / f"{seq_name}_type.json"


def _parse_cached_file(path):
    """Read a 4-column topology TSV back into row tuples."""
    rows = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line:
                rows.append(tuple(line.split("\t")))
    return rows


def _write_atomic(path, text):
    """Write text to path through a .tmp file, so a killed run leaves no partial file."""
    tmp = Path(str(path) + ".tmp")
    tmp.write_text(text)
    os.replace(tmp, path)


def main(fasta_in, email, workingdir, clients_folder, outputfile, report=None,
         job_id_cb=None, resume_job_ids=None):
    """Write fasta_in's DeepTMHMM2 topology rows to outputfile from the v2 cache, else
    predict on demand; email / job_id_cb / resume_job_ids are unused (no network job)."""
    reporter = resolve_reporter(report)
    seq_name, seq = read_fasta(fasta_in)
    topo_path, type_path = _cache_paths(seq_name)

    if topo_path.exists():
        # older v2 cache files carry the pre-split "DeepTMHMM" label
        rows = [(relabel_legacy(r[0], "v2"), *r[1:]) for r in _parse_cached_file(topo_path)]
        meta = json.loads(type_path.read_text()) if type_path.exists() else {}
        source_note = "cached bulk scan"
    else:
        _report(reporter, f"No cached DeepTMHMM2 prediction for {seq_name}; predicting on "
                f"demand ({deeptmhmm2_config()['device']}).", stage="topology_deeptmhmm2")
        results, types = predict_topology_v2([(seq_name, str(seq))])
        regions = results.get(seq_name)
        # every real v2 prediction has at least one segment; none means it failed
        if not regions:
            raise RuntimeError(f"DeepTMHMM2 returned no prediction for {seq_name}; "
                               "not writing an empty result.")
        rows = [(source_for_model("v2"), str(start), str(stop), region)
                for region, start, stop in regions]
        meta = types.get(seq_name, {})
        # type before topology: the topology file marks the cache entry complete
        _write_atomic(type_path, json.dumps(meta))
        _write_atomic(topo_path, "".join("\t".join(r) + "\n" for r in rows))
        source_note = "on-demand prediction"

    with open(outputfile, "w") as f_out:
        for row in rows:
            print("\t".join(row), file=f_out)
    sha = deeptmhmm2_config()["sha"]
    # tool / version: the label and version the Results panes show (utils.results.source_versions)
    meta = dict(meta, model="DeepTMHMM2 (local)", sha=sha, sequence=seq_name, source=source_note,
                tool=source_for_model("v2"), version=f"local {sha[:7]}" if sha else None)
    with open(f"{outputfile}.meta.json", "w") as f_meta:
        json.dump(meta, f_meta)

    shown = ", ".join(sorted({r[3] for r in rows if len(r) > 3 and r[3]}))
    _report(reporter, f"Found {len(rows)} topology region(s) for {seq_name} ({source_note}): "
            f"{shown}", stage="done")


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description="DeepTMHMM2 topology, local (cache or on demand)")
    parser.add_argument("-f", "--fasta", dest="FASTA_IN", required=True,
                        help="name of fasta file containing seq.")
    parser.add_argument("--output", dest="OUTPUT", required=True, help="output file name")
    args, _ = parser.parse_known_args()
    main(args.FASTA_IN, "", ".", "scripts/", args.OUTPUT)
