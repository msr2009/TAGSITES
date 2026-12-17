"""
conservation_local.py

Local DIAMOND + MAFFT backend for ortholog conservation scoring — searches
one or more local DIAMOND databases built by scripts/reference_data.py
(default: full Swiss-Prot plus all unreviewed Rhabditida TrEMBL — see its
fetch_swissprot()/fetch_rhabditida_trembl()) instead of submitting an EBI BLAST
job, aligns with MAFFT instead of a Clustal Omega job, then feeds the
alignment to the same score_conservation_py3.py used by conservation_remote.py
— so downstream code (utils/results.py, utils/scoring.py) sees the exact same
.aln/.jsd/.isoforms.json files regardless of which backend produced them.

The set of databases to search — and each one's own evalue/max_target_seqs/
sensitivity — is config-driven (batch.config.json's conservation_local.
search_databases list), not hardcoded, so a database can be added, removed,
or retuned without touching this file. Every search runs with
--ultra-sensitive by default (DIAMOND's closest available approximation to
real NCBI BLASTP sensitivity — conservation_remote.py submits an actual
BLASTP job, so this backend shouldn't quietly trade sensitivity for DIAMOND's
faster default mode) unless a database entry overrides "sensitivity".

Reuses blast_orthologs.py's pure helpers (group_hits_by_species,
format_seq_label, ensure_query_in_alignment_set) and derive_isoforms.py
unchanged, by shaping DIAMOND's TSV output into the same "hits" list schema
EBI's BLAST JSON uses — no changes needed to either of those modules to
support a second conservation backend, or to support searching more than one
database. Hits from every configured database are merged and re-sorted by
ascending e-value before being handed off, since group_hits_by_species()/
derive_isoforms() both assume the hit list arrives best-first (e.g.
derive_isoforms()'s "first hit is the query's own species" heuristic) — a
naive concatenation across databases would silently violate that whenever a
later database's best hit actually outranks an earlier database's.

Score/rank differences from conservation_remote.py are still expected
(DIAMOND is not NCBI BLAST, MAFFT is not Clustal Omega) — see the plan's
Verification step 1 for the parity bar (rank correlation, not byte equality).

Proteome-scale batching: a per-protein DIAMOND call is dominated by database
setup (~55 s each against Swiss-Prot + Rhabditida TrEMBL), so
scripts/conservation_presearch.py searches thousands of proteins per call and
caches each one's raw hit list at {out_dir}/conservation_hits/{crc64}.json.
main() uses that cache when present (hits are identical to a single-query
search) and falls back to its own DIAMOND call otherwise.

Config knobs (batch.config.json "conservation_local"): threads (DIAMOND
--threads; absent = DIAMOND's default of all cores), chunk_size (queries per
batched call), render_alignment_pdf (default true; batch runs set false). An
alignment PDF can be rendered later with
build_heatmap_reportlab.plot_alignment_reportlab("<run>_conservation.aln").
"""

import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

from Bio.SeqUtils.CheckSum import crc64

from site_selection_util import read_fasta

sys.path.insert(0, str(Path(__file__).parent))
from progress import report as _report, resolve_reporter
from providers import _load_config as _load_batch_config
from derive_isoforms import derive_isoforms
from famsa_align import mask_residues, restore_residues

# MAFFT rejects selenocysteine (U); it aligns as C and is restored afterwards
_MAFFT_MASK = {"U": "C"}

_STITLE_OS_RE = re.compile(r"OS=(.*?)\s+OX=")

# default search-database list when batch.config.json has no conservation_local
# key at all — keeps an unconfigured setup working (Swiss-Prot only) rather
# than erroring outright
_DEFAULT_SEARCH_DATABASES = [{"name": "swissprot", "evalue": 1e-10, "max_target_seqs": 100}]

_DEFAULT_SENSITIVITY = "ultra-sensitive"


def _reference_dir(cfg=None):
    cfg = cfg or _load_batch_config().get("reference_data", {})
    out_dir = Path(cfg.get("out_dir", "data/reference"))
    if not out_dir.is_absolute():
        out_dir = Path(__file__).parent.parent / out_dir
    return out_dir


def _local_config():
    """Return the active config's conservation_local block ({} if absent)."""
    return _load_batch_config().get("conservation_local", {})


def hits_cache_dir():
    """Directory of batch-search hit lists, one {crc64}.json per sequence."""
    return _reference_dir() / "conservation_hits"


def hits_cache_path(seq):
    """Cache file for a sequence's raw DIAMOND hits, keyed by its CRC64 (the same
    sequence key local_store.py and uniprot_api.py use).
    """
    return hits_cache_dir() / f"{crc64(str(seq))}.json"


def _load_cached_hits(seq):
    """Return the batch-searched hit list for seq, or None if it was never searched
    (an empty list is a legal "searched, no hits" result).
    """
    path = hits_cache_path(seq)
    if not path.exists():
        return None
    with open(path) as f:
        return json.load(f)


def _load_search_databases():
    """Return the configured list of search-database dicts, each with a
    resolved 'path' key added (out_dir/{name}.dmnd). Raises FileNotFoundError
    naming any database file that doesn't exist yet and the fetch command to
    build it, so a missing/mistyped database fails loudly rather than
    silently searching fewer databases than configured.
    """
    ref_dir = _reference_dir()
    entries = _load_batch_config().get("conservation_local", {}).get(
        "search_databases", _DEFAULT_SEARCH_DATABASES
    )
    resolved = []
    for entry in entries:
        entry = dict(entry)
        path = ref_dir / f"{entry['name']}.dmnd"
        if not path.exists():
            raise FileNotFoundError(
                f"{path} not found — run `python scripts/reference_data.py "
                f"--only {entry['name']}` first."
            )
        entry["path"] = path
        entry.setdefault("sensitivity", _DEFAULT_SENSITIVITY)
        resolved.append(entry)
    return resolved


def _parse_sseqid(sseqid):
    """UniProt FASTA headers are 'sp|ACCESSION|ENTRYNAME' or 'tr|ACCESSION|...';
    DIAMOND's sseqid is the first whitespace-delimited token, i.e. that whole
    string. Return the bare accession (middle pipe field), or the raw sseqid
    if it doesn't look like that format.
    """
    parts = sseqid.split("|")
    return parts[1] if len(parts) >= 3 else sseqid


def _parse_species(stitle):
    """Extract the OS=... organism name out of a UniProt FASTA description line."""
    m = _STITLE_OS_RE.search(stitle)
    return m.group(1) if m else ""


def _run_diamond_blastp_one(query_fasta, db_entry, evalue, workdir, threads=None):
    """Run `diamond blastp` against one configured database and return
    {query_id: [hit dicts]} — every query in query_fasta appears as a key, with
    an empty list when it had no hits. Each hit dict is in the same raw shape
    blast_orthologs.hit_to_dict() expects (i.e. one EBI-BLAST-JSON hit record
    each), tagged with a "source_db" key naming the database — a harmless extra
    field existing consumers (hit_to_dict(), derive_isoforms()) simply don't read.
    threads maps to DIAMOND --threads (None = DIAMOND's default, all cores).
    """
    out_tsv = Path(workdir) / f"diamond_{db_entry['name']}.tsv"
    fields = ["qseqid", "sseqid", "stitle", "pident", "evalue", "qstart", "qend",
              "sstart", "send", "bitscore", "length", "full_sseq"]
    max_target_seqs = db_entry.get("max_target_seqs", 50)
    # whichever is looser: the per-database floor bounds cost, but it must not silently
    # override a task that asked for a looser search. The default tasks now search at
    # e-value 1.0 and filter on min_bits_per_res instead, and taking the database value
    # unconditionally would have truncated the hit list at 1e-10 before that filter ran,
    # leaving the remote backend (which sends the task's value to EBI) the only one
    # honouring the setting.
    db_evalue = max(float(db_entry.get("evalue", evalue)), float(evalue))
    sensitivity = db_entry.get("sensitivity", _DEFAULT_SENSITIVITY)
    cmd = [
        "diamond", "blastp",
        "--query", str(query_fasta),
        "--db", str(db_entry["path"]),
        "--out", str(out_tsv),
        "--outfmt", "6", *fields,
        "--max-target-seqs", str(max_target_seqs),
        "--evalue", str(db_evalue),
        f"--{sensitivity}",
        "--quiet",
    ]
    if threads:
        cmd += ["--threads", str(threads)]
    subprocess.run(cmd, check=True)

    # seed every query id so "searched, no hits" is distinguishable from "not searched"
    hits_by_query = {}
    with open(query_fasta) as f:
        for line in f:
            if line.startswith(">"):
                hits_by_query[line[1:].split()[0]] = []
    with open(out_tsv) as f:
        for line in f:
            (qseqid, sseqid, stitle, pident, ev, qstart, qend,
             sstart, send, bitscore, align_len, full_sseq) = line.rstrip("\n").split("\t")
            hits_by_query[qseqid].append({
                "hit_acc": _parse_sseqid(sseqid),
                "hit_os": _parse_species(stitle),
                # full UniProt description, as EBI's BLAST JSON supplies it; carries GN=
                "hit_desc": stitle,
                "source_db": db_entry["name"],
                "hit_hsps": [{
                    "hsp_expect": ev,
                    "hsp_identity": pident,
                    "hsp_hit_to": send,
                    "hsp_hit_from": sstart,
                    # named as EBI's BLAST JSON names them, so hit_to_dict()'s
                    # bits_per_res works the same for either backend
                    "hsp_bit_score": bitscore,
                    "hsp_align_len": align_len,
                    "hsp_hseq": full_sseq,
                }],
            })
    return hits_by_query


def _run_diamond_blastp_by_query(query_fasta, db_entries, evalue, workdir, threads=None):
    """Run diamond blastp against every configured database and return
    {query_id: merged hit list}, each list re-sorted by ascending e-value —
    group_hits_by_species()/derive_isoforms() both assume the incoming hit list
    is already best-first (see this module's docstring), which only holds
    automatically within a single database's own output, not across several
    concatenated together.
    """
    merged = {}
    for db_entry in db_entries:
        per_db = _run_diamond_blastp_one(query_fasta, db_entry, evalue, workdir, threads)
        for qid, hits in per_db.items():
            merged.setdefault(qid, []).extend(hits)
    for hits in merged.values():
        hits.sort(key=lambda h: float(h["hit_hsps"][0]["hsp_expect"]))
    return merged


def _run_diamond_blastp(query_fasta, db_entries, n, evalue, workdir, threads=None):
    """Single-query convenience wrapper: the merged, e-value-sorted hit list for
    the one sequence in query_fasta.
    """
    by_query = _run_diamond_blastp_by_query(query_fasta, db_entries, evalue, workdir, threads)
    return next(iter(by_query.values()), [])


def main(fasta_in, email, workingdir, name, output,
         n, evalue, db, length_percent,
         align_full_seqs, taxid, clients_folder, exclude_paralogs,
         taxid_file=None, min_perfect_len=40, min_bits_per_res=0.0,
         report=None, job_id_cb=None, resume_job_ids=None):
    """DIAMOND blastp -> filter hits -> MAFFT align -> JSD scoring.

    Same signature as conservation_remote.main(); email/db/taxid/taxid_file/
    job_id_cb/resume_job_ids are accepted but unused (no EBI job is submitted,
    so there's nothing to tag or resume, and no per-database/taxid restriction
    beyond the fixed reference set this backend searches). align_full_seqs is
    also accepted but unused — full subject sequences come from the local
    reference DB at no extra cost, so there's no cheap/expensive path to
    choose between here the way there is for a per-hit EBI dbfetch.
    """
    from blast_orthologs import group_hits_by_species, format_seq_label, ensure_query_in_alignment_set
    from blast_orthologs import write_conservation_meta

    reporter = resolve_reporter(report)
    seq_name, seq = read_fasta(fasta_in)
    seq_len = float(len(seq))
    out_prefix = str(Path(output).with_suffix(""))
    local_cfg = _local_config()

    ###########################
    # DIAMOND SEARCH (or batch-search cache)
    ###########################

    # scripts/conservation_presearch.py's batched search, when it has covered this sequence
    raw_hits = _load_cached_hits(seq)
    if raw_hits is not None:
        _report(reporter, "Using cached batch DIAMOND search results.", stage="blast_submit")
    else:
        db_entries = _load_search_databases()
        db_names = ", ".join(e["name"] for e in db_entries)
        _report(reporter, f"Searching local reference database(s) ({db_names}) with DIAMOND…",
                stage="blast_submit")
        with tempfile.TemporaryDirectory() as tmpdir:
            query_fasta = Path(tmpdir) / "query.fa"
            query_fasta.write_text(f">{seq_name}\n{seq}\n")
            raw_hits = _run_diamond_blastp(query_fasta, db_entries, n, evalue, tmpdir,
                                           threads=local_cfg.get("threads"))

    blast_output = {"query_len": int(seq_len), "hits": raw_hits}
    blast_json_path = f"{out_prefix}.json.json"
    with open(blast_json_path, "w") as f:
        json.dump(blast_output, f)

    if not raw_hits:
        _report(reporter, "DIAMOND returned no hits — check the sequence and search parameters.",
                stage="blast", level="error")
        return
    query_species = raw_hits[0]["hit_os"]

    _report(reporter, "Detecting isoforms…", stage="isoforms")
    iso_result = derive_isoforms(blast_output, min_perfect_len=min_perfect_len)
    isoform_path = f"{out_prefix}.isoforms.json"
    with open(isoform_path, "w") as _f:
        json.dump(iso_result, _f)
    n_iso = len(iso_result["isoforms"])
    if n_iso:
        _report(reporter, f"Found {n_iso} isoform(s) (source: {iso_result['source']}).", stage="isoforms")
    else:
        _report(reporter, "No additional isoforms detected (single-isoform gene).", stage="isoforms")

    blast_hits = group_hits_by_species(raw_hits, query_species, len(seq),
                                       evalue, length_percent, exclude_paralogs, n,
                                       min_bits_per_res=min_bits_per_res)

    ###########################
    # BUILD ALIGNMENT SET
    ###########################

    input_match = ""
    fasta_str_list = []
    ordered_hits = [(s, h) for s in blast_hits for h in blast_hits[s]]
    for _, h in ordered_hits:
        label = format_seq_label(h["acc"], h["species"])
        hit_seq = h["hitseq"]
        if hit_seq == seq:
            _report(reporter, f"found match to input: {label}", stage="dbfetch")
            input_match = label
        fasta_str_list.append(">{}\n{}\n".format(label, hit_seq))

    if input_match == "":
        _report(reporter, "no exact match to input; using best hit as query", stage="dbfetch")
    fasta_str_list, input_match = ensure_query_in_alignment_set(
        fasta_str_list, input_match, seq_name, seq)

    # record how deep this search went, so a track's depth is never anonymous
    write_conservation_meta(out_prefix, "local",
                            ",".join(e["name"] for e in _load_search_databases()),
                            evalue, n, blast_hits, len(fasta_str_list), min_bits_per_res)

    ###########################
    # ALIGN WITH MAFFT (local)
    ###########################

    fasta_out_path = f"{out_prefix}.fasta"
    with open(fasta_out_path, "w") as fasta_out:
        fasta_out.write("".join(fasta_str_list))

    aln_path = f"{out_prefix}.aln"
    if len(fasta_str_list) <= 1:
        _report(reporter, "only one sequence; skipping MAFFT, copying input as .aln", stage="align")
        with open(aln_path, "w") as f:
            f.write("".join(fasta_str_list))
    else:
        _report(reporter, "Running MAFFT…", stage="align_submit")
        # MAFFT rejects selenocysteine (U), so it aligns a U -> C copy and U is restored after
        mafft_in_path = f"{out_prefix}.mafft_in.fasta"
        with open(mafft_in_path, "w") as f:
            f.write(mask_residues("".join(fasta_str_list), _MAFFT_MASK))
        try:
            with open(aln_path, "w") as aln_out:
                # --thread 1 keeps MAFFT single-threaded so batch workers stay within the thread cap
                subprocess.run(["mafft", "--thread", "1", "--auto", "--quiet", mafft_in_path],
                               check=True, stdout=aln_out)
        finally:
            os.remove(mafft_in_path)
        restore_residues(aln_path, fasta_str_list, _MAFFT_MASK)
        _report(reporter, f"Alignment written → {aln_path}", stage="align")

    ###########################
    # RENDER ALIGNMENT IMAGE
    ###########################

    # batch runs set render_alignment_pdf=false; the PDF can be rendered later from the .aln
    if local_cfg.get("render_alignment_pdf", True):
        try:
            _aln_seqs = sum(1 for ln in open(aln_path) if ln.startswith(">"))
            _aln_len = next((len(ln.rstrip()) for ln in open(aln_path) if not ln.startswith(">")), 0)
            _report(reporter,
                    f"Rendering alignment image ({_aln_seqs} sequences × {_aln_len} positions)…",
                    stage="align_img")
        except Exception:
            _report(reporter, "Rendering alignment image…", stage="align_img")

        try:
            import build_heatmap_reportlab
            build_heatmap_reportlab.plot_alignment_reportlab(aln_path)
            _report(reporter, "Alignment image saved.", stage="align_img")
        except Exception as e:
            _report(reporter, f"alignment image generation failed: {e}", stage="align_img",
                    level="warning")

    ###########################
    # CALCULATE JSD
    ###########################

    import score_conservation_py3 as sc
    best_hit_name = input_match
    jsd_path = f"{out_prefix}.jsd"
    _scripts = str(Path(__file__).parent) + "/"
    blosum_bg = [0.078, 0.051, 0.041, 0.052, 0.024, 0.034, 0.059, 0.083, 0.025,
                 0.062, 0.092, 0.056, 0.024, 0.044, 0.043, 0.059, 0.055, 0.014, 0.034, 0.072]
    _report(reporter, f"Scoring conservation: {aln_path} → {jsd_path}", stage="score")
    with open(jsd_path, "w") as jsd_out:
        sc.main(
            align_file=aln_path,
            window_size=3,
            win_lam=0.5,
            outfile_name=jsd_out,
            s_matrix_file=f"{_scripts}matrix/blosum62.bla",
            bg_distribution=blosum_bg,
            scoring_function=sc.js_divergence,
            use_seq_weights=True,
            gap_cutoff=0.75,
            use_gap_penalty=True,
            seq_specific_output=best_hit_name.rstrip(),
            normalize_scores=False,
        )
    return 0
