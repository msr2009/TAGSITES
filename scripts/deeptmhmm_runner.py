"""
deeptmhmm_runner.py

Shared subprocess bridge to DeepTMHMM 1.0 (academic license), used by
scripts/topology_deeptmhmm.py (per-protein backend) and
scripts/build_topology_cache.py (bulk pre-scan). DeepTMHMM's own predict.py
is not importable — it runs argparse at module scope, resolves its model
files relative to cwd, and exit(1)s if the output directory already exists —
so it is driven as a subprocess in a dedicated conda env, with vendor code
left unmodified (required by its academic license).

DeepTMHMM writes {output_dir}/TMRs.gff3 with rows
`prot_id \t region \t start \t end`, region one of inside/outside/TMhelix/
signal/periplasm/Beta sheet. Those region words are kept verbatim here (not
translated into Phobius's Transmembrane/Cytoplasmic/... vocabulary) — see
~/.claude/plans/i-m-considering-a-large-humble-sun.md.

generate_esm_embeddings() writes one embedding file per sequence into
{output_dir}/embeddings and never deletes them; since that directory lives
inside the temp output dir this module creates per call, deleting the whole
temp dir after parsing reclaims that scratch.

DeepTMHMM2 (predict_topology_v2) is driven the same way: its `dtm2` CLI runs
as a subprocess in its own env (torch 2.10 / pandas 3 / ESM2, incompatible
with the tagsites pins), always with --simplify-io so region words match v1's
plus transit_peptide / reentrant / interfacial. Settings are the v2_* keys of
the same "deeptmhmm" config block. Device "mps" is refused: the DeepTMHMM2
README reports numerically inconsistent ESM2 embeddings on it.
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from providers import _load_config as _load_batch_config

_KNOWN_REGIONS = {"inside", "outside", "TMhelix", "signal", "periplasm", "Beta sheet",
                  "transit_peptide", "reentrant", "interfacial"}


def _deeptmhmm_config():
    """Read the deeptmhmm config block (install_dir, python, ...) via the same
    active-config path providers.py already resolves, so TAGSITES_BATCH_CONFIG
    selects it consistently with every other backend.
    """
    cfg = _load_batch_config().get("deeptmhmm", {})
    if "install_dir" not in cfg or "python" not in cfg:
        raise RuntimeError(
            "deeptmhmm config block missing install_dir/python — set batch.config.json's "
            '"deeptmhmm": {"install_dir": ..., "python": ...} to the DeepTMHMM checkout '
            "and its conda env's python interpreter."
        )
    return cfg


def _parse_tmrs_gff3(path):
    """Read TMRs.gff3 into {seq_id: [(region, start, stop), ...]}, one entry per
    sequence including sequences with zero regions (an empty list is a legal,
    meaningful "predicted, no regions" result, not "not predicted").
    """
    results = {}
    current_id = None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line or line.startswith("#") or line == "//" or line.startswith("##"):
                # a "# <id> Length: ..." comment line announces the next record
                if line.startswith("# ") and "Length:" in line:
                    current_id = line[2:].split(" Length:")[0].strip()
                    results.setdefault(current_id, [])
                continue
            fields = line.split("\t")
            if len(fields) < 4:
                continue
            seq_id, region, start, stop = fields[0], fields[1], fields[2], fields[3]
            if region not in _KNOWN_REGIONS:
                print(f"[deeptmhmm_runner] warning: unrecognized region '{region}' for {seq_id}",
                      file=sys.stderr)
            results.setdefault(seq_id, []).append((region, int(start), int(stop)))
    return results


def parse_tmrs_gff3_v2(path):
    """Read a DeepTMHMM2 TMRs.gff3 into {seq_id: [(region, start, stop), ...]}."""
    results = {}
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            # "## <id> Length: N" announces a record, so a record with no rows still appears
            if line.startswith("## ") and "Length:" in line:
                results.setdefault(line[3:].split(" Length:")[0].strip(), [])
                continue
            if not line or line.startswith("#") or line == "//":
                continue
            # v2 rows: id, source, region, start, end, then four "." columns
            fields = line.split("\t")
            if len(fields) < 5:
                continue
            seq_id, region, start, stop = fields[0], fields[2], fields[3], fields[4]
            if region not in _KNOWN_REGIONS:
                print(f"[deeptmhmm_runner] warning: unrecognized region '{region}' for {seq_id}",
                      file=sys.stderr)
            results.setdefault(seq_id, []).append((region, int(start), int(stop)))
    return results


def predict_topology(records):
    """Run DeepTMHMM over `records` ([(name, seq), ...]) and return
    {name: [(region, start, stop), ...]}, including an empty list for any
    sequence DeepTMHMM assigned zero regions.

    Sequences are deduplicated before invoking: predict.py keys its internal
    prediction maps by sequence content, not id, so two identical sequences
    under different ids would otherwise silently collapse to one output
    record. The result is fanned back out to every original name.
    """
    cfg = _deeptmhmm_config()
    install_dir = Path(cfg["install_dir"])
    python_bin = cfg["python"]

    # dedupe by sequence, keep first name seen as the representative id
    seq_to_names = {}
    for name, seq in records:
        seq_to_names.setdefault(seq, []).append(name)
    unique_records = [(names[0], seq) for seq, names in seq_to_names.items()]

    tmp_root = tempfile.mkdtemp(prefix="deeptmhmm_")
    try:
        fasta_path = Path(tmp_root) / "input.fasta"
        with open(fasta_path, "w") as f:
            for name, seq in unique_records:
                f.write(f">{name}\n{seq}\n")

        out_dir = Path(tmp_root) / "out"
        result = subprocess.run(
            [python_bin, "predict.py", "--fasta", str(fasta_path), "--output-dir", str(out_dir)],
            cwd=str(install_dir), capture_output=True, text=True,
        )
        gff3_path = out_dir / "TMRs.gff3"
        if not gff3_path.exists():
            raise RuntimeError(
                f"DeepTMHMM did not produce TMRs.gff3 (exit {result.returncode}). "
                f"stderr tail:\n{result.stderr[-2000:]}"
            )
        by_representative = _parse_tmrs_gff3(gff3_path)
    finally:
        # reclaims the ESM embeddings written under out_dir/embeddings
        shutil.rmtree(tmp_root, ignore_errors=True)

    # fan the deduped result back out to every original name
    results = {}
    for seq, names in seq_to_names.items():
        representative = names[0]
        regions = by_representative.get(representative, [])
        for name in names:
            results[name] = regions
    return results


def deeptmhmm2_config():
    """The deeptmhmm block's v2 settings with defaults; raises when v2_python is unset."""
    cfg = _load_batch_config().get("deeptmhmm", {})
    if not cfg.get("v2_python"):
        raise RuntimeError(
            "deeptmhmm.v2_python is not set — point it at the DeepTMHMM2 env's python "
            "(see docs/DEEPTMHMM2_RECOMPUTE_PLAN.md)."
        )
    v2 = {
        "python": cfg["v2_python"],
        # dtm2 is the console script installed beside the env's python
        "dtm2": cfg.get("v2_dtm2") or str(Path(cfg["v2_python"]).parent / "dtm2"),
        "model_dir": cfg.get("v2_model_dir"),
        "torch_home": cfg.get("v2_torch_home"),
        "tmp_dir": cfg.get("v2_tmp_dir"),
        "device": cfg.get("device", "cpu"),
        "threads": int(cfg.get("v2_threads", 8)),
        "args": cfg.get("v2_args", ["--simplify-io"]),
        "sha": cfg.get("v2_sha", ""),
        "cache_dir": cfg.get("v2_cache_dir"),
        "timeout_s": cfg.get("v2_timeout_s"),
    }
    if v2["device"] == "mps":
        raise RuntimeError("deeptmhmm.device 'mps' is not allowed for DeepTMHMM2 (ESM2 "
                           "embeddings are numerically inconsistent there); use cpu or cuda.")
    return v2


def dtm2_command(fasta_path, out_dir, v2):
    """The dtm2 argument list for one invocation."""
    cmd = [v2["dtm2"], str(fasta_path), str(out_dir)] + list(v2["args"])
    # each optional flag is passed only when configured, so dtm2's own defaults apply otherwise
    if v2["model_dir"]:
        cmd += ["--model-dir", str(v2["model_dir"])]
    if v2["device"]:
        cmd += ["--device", v2["device"]]
    if v2["threads"]:
        cmd += ["--threads", str(v2["threads"])]
    return cmd


def dtm2_env(v2):
    """Subprocess environment: CPU thread caps and the ESM2 weight cache location."""
    env = dict(os.environ)
    n = str(v2["threads"])
    # torch, MKL and OpenMP each size their own pools; all three are capped
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        env[key] = n
    if v2["torch_home"]:
        env["TORCH_HOME"] = str(v2["torch_home"])
    if v2["tmp_dir"]:
        env["TMPDIR"] = str(v2["tmp_dir"])
    return env


def read_v2_types(path, ids):
    """{id: {"type", "membrane_types"}} from predictions.json; entries without an id are
    matched to `ids` by position. {} when the file is absent or unreadable."""
    try:
        entries = json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return {}
    if isinstance(entries, dict):
        entries = list(entries.values())
    types = {}
    for i, entry in enumerate(entries):
        if not isinstance(entry, dict):
            continue
        # the id key name is not documented; the common spellings are tried, then position
        key = next((entry[k] for k in ("id", "name", "sequence_id", "header") if k in entry),
                   ids[i] if i < len(ids) else None)
        if key is not None:
            types[str(key).split()[0]] = {"type": entry.get("type"),
                                          "membrane_types": entry.get("membrane_types", [])}
    return types


def predict_topology_v2(records, device=None):
    """Run DeepTMHMM2 over `records` ([(name, seq), ...]); return ({name: regions},
    {name: type_info}). Names absent from the output are absent from the result (the
    caller logs them); ids in the output that were never sent raise RuntimeError."""
    v2 = deeptmhmm2_config()
    if device:
        v2["device"] = device

    # dedupe by sequence, as for v1; the first name is the representative id sent to dtm2
    seq_to_names = {}
    for name, seq in records:
        seq_to_names.setdefault(seq, []).append(name)
    unique_records = [(names[0], seq) for seq, names in seq_to_names.items()]
    sent = [name for name, _ in unique_records]

    tmp_root = tempfile.mkdtemp(prefix="deeptmhmm2_", dir=v2["tmp_dir"] or None)
    try:
        fasta_path = Path(tmp_root) / "input.fasta"
        with open(fasta_path, "w") as f:
            for name, seq in unique_records:
                f.write(f">{name}\n{seq}\n")
        out_dir = Path(tmp_root) / "results"
        try:
            result = subprocess.run(dtm2_command(fasta_path, out_dir, v2), cwd=tmp_root,
                                    env=dtm2_env(v2), capture_output=True, text=True,
                                    timeout=v2["timeout_s"])
        except subprocess.TimeoutExpired as e:
            raise RuntimeError(f"dtm2 timed out after {v2['timeout_s']} s") from e
        gff3_path = out_dir / "TMRs.gff3"
        if result.returncode != 0 or not gff3_path.exists():
            raise RuntimeError(
                f"dtm2 did not produce TMRs.gff3 (exit {result.returncode}). "
                f"stderr tail:\n{result.stderr[-2000:]}"
            )
        by_representative = parse_tmrs_gff3_v2(gff3_path)
        types_by_representative = read_v2_types(out_dir / "predictions.json", sent)
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)

    # an id that was never sent means the output belongs to some other input
    foreign = sorted(set(by_representative) - set(sent))
    if foreign:
        raise RuntimeError(f"dtm2 output has ids that were not sent: {foreign[:5]}")

    # fan out to every original name; a name dtm2 left out stays absent
    results, types = {}, {}
    for seq, names in seq_to_names.items():
        rep = names[0]
        if rep not in by_representative:
            continue
        for name in names:
            results[name] = by_representative[rep]
            if rep in types_by_representative:
                types[name] = types_by_representative[rep]
    return results, types
