"""
proteome_db.py

Read-only lookup over the SQLite file built by scripts/build_proteome_db.py: find a protein
by accession, gene name or WormBase name, then pull its features, per-residue tracks,
tag-site scores (computed on demand, never stored), curated sites, isoforms, run status and
reagents as DataFrames, or run
any SQL with query(). The file is opened read-only and immutable because SQLite locking is
unreliable on network volumes.

Numbers in the database are scaled integers (build_proteome_db.SCALE); the get_* functions
return them unscaled. query() returns the raw stored values.

    python scripts/proteome_db.py lookup trxr-1
    python scripts/proteome_db.py sql "SELECT track, COUNT(*) FROM features GROUP BY track"
    python scripts/proteome_db.py export Q17745 /path/to/run_folder

Matt Rich, 2026
"""

import argparse
import functools
import hashlib
import json
import re
import sqlite3
import sys
from pathlib import Path

import pandas as pd

_REPO_ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(_REPO_ROOT))

from build_proteome_db import SCALE  # noqa: E402
from topology_labels import model_from_meta, relabel_legacy, source_for_model  # noqa: E402

# the reagent parameters run_reagents / the batch stage designed with
ARM_LENGTH, PAM, SEED_LEN = 1000, "NGG", 15


# set_default_path() replaces the configured database for the rest of the process
_PATH_OVERRIDE = {"path": None}


def default_path():
    """The database in use: set_default_path()'s, else batch.config.json's proteome_db.path."""
    if _PATH_OVERRIDE["path"]:
        return Path(_PATH_OVERRIDE["path"])
    from providers import _load_config

    cfg = _load_config().get("proteome_db", {})
    p = Path(cfg.get("path") or "data/runs/proteome_v1/proteome.sqlite3")
    return p if p.is_absolute() else _REPO_ROOT / p


def set_default_path(path):
    """Use another database file from now on in this process (None: back to the config)."""
    if path is not None:
        describe(path)   # raises unless it is a readable proteome database
    _PATH_OVERRIDE["path"] = str(path) if path is not None else None


def describe(path=None):
    """Summary of a database file: path, size, build metadata, protein and gene counts."""
    path = Path(path) if path else default_path()
    conn = open_db(path)
    try:
        tables = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        if not {"proteins", "meta"} <= tables:
            raise ValueError("{} is not a proteome database (no proteins/meta tables)".format(path))
        meta = dict(conn.execute("SELECT key, value FROM meta WHERE key IN "
                                 "('built', 'git_commit', 'stages', 'run_dir')").fetchall())
        n, genes = conn.execute("SELECT COUNT(*), COUNT(DISTINCT COALESCE(wb_gene, "
                                "wormbase_gene, gene_name, id)) FROM proteins").fetchone()
    finally:
        conn.close()
    return {"path": str(path), "size_gb": path.stat().st_size / 1e9, "proteins": n,
            "genes": genes, **meta}


def app_match_enabled():
    """True when batch.config.json's proteome_db.app_match is on and the file exists."""
    from providers import _load_config

    cfg = _load_config().get("proteome_db", {})
    return bool(cfg.get("app_match")) and default_path().exists()


def open_db(path=None):
    """A read-only, immutable connection (no locking, safe on a network volume)."""
    path = Path(path) if path else default_path()
    if not path.exists():
        raise FileNotFoundError("{} not found; build it with scripts/build_proteome_db.py".format(path))
    return sqlite3.connect("file:{}?mode=ro&immutable=1".format(path), uri=True)


def query(sql, params=(), conn=None):
    """Run any SELECT and return a DataFrame of the raw stored values."""
    own = conn is None
    conn = conn or open_db()
    try:
        return pd.read_sql_query(sql, conn, params=params)
    finally:
        if own:
            conn.close()


def find_protein(term, conn=None):
    """Proteins matching a term: accession, id, gene name, WormBase gene / transcript / locus.

    Case-insensitive and exact (so `trxr-1` finds both trxr-1 proteins); returns one row per
    protein without the sequence. Another UniProt entry with the same sequence (sequence_aliases,
    e.g. G5EDB7 for Q7K7A3) finds the protein too.
    """
    sql = """SELECT DISTINCT p.pid, p.id, p.kind, p.accession, p.gene_name, p.wormbase_gene,
                    p.wormbase_transcript, p.wb_transcript, p.wb_gene, p.seq_length,
                    p.has_structure, p.sequence_differs
             FROM proteins p LEFT JOIN wb_transcripts w ON w.pid = p.pid
             WHERE p.id = :t COLLATE NOCASE OR p.accession = :t COLLATE NOCASE
                OR p.gene_name = :t COLLATE NOCASE OR p.wormbase_gene = :t COLLATE NOCASE
                OR p.wormbase_transcript = :t COLLATE NOCASE OR p.wb_transcript = :t COLLATE NOCASE
                OR p.wb_gene = :t COLLATE NOCASE OR w.locus = :t COLLATE NOCASE
                OR p.wormbase_transcript = 'CELE_' || :t COLLATE NOCASE
                OR lower(w.transcript) GLOB lower(:t) || '[a-z]'{aliases}
             ORDER BY p.pid"""
    own = conn is None
    conn = conn or open_db()
    try:
        # databases built before sequence_aliases existed lack the table
        alias_sql = ("\n                OR p.crc64 IN (SELECT crc64 FROM sequence_aliases "
                     "WHERE accession = :t COLLATE NOCASE)") if _has_table(conn, "sequence_aliases") else ""
        return pd.read_sql_query(sql.format(aliases=alias_sql), conn, params={"t": term})
    finally:
        if own:
            conn.close()


@functools.lru_cache(maxsize=4)
def _crc_index(path):
    """{crc64: [pid, ...]} for the database at path, built once per process (~30 ms)."""
    index = {}
    conn = open_db(path)
    try:
        for pid, crc in conn.execute("SELECT pid, crc64 FROM proteins"):
            index.setdefault(crc, []).append(pid)
    finally:
        conn.close()
    return index


def match_sequence(seq, conn=None, path=None):
    """Proteins whose stored sequence equals seq exactly, one row each with reagent status.

    CRC64 narrows the candidates through an in-memory index; the stored sequence confirms
    each one. Whitespace, case and a trailing stop are ignored.
    """
    from Bio.SeqUtils.CheckSum import crc64

    seq = "".join(seq.split()).upper().rstrip("*")
    if not seq:
        return pd.DataFrame()
    path = Path(path) if path else default_path()
    pids = _crc_index(str(path)).get(crc64(seq), [])
    if not pids:
        return pd.DataFrame()
    own = conn is None
    conn = conn or open_db(path)
    try:
        marks = ",".join("?" * len(pids))
        df = pd.read_sql_query(
            "SELECT p.pid, p.id, p.kind, p.accession, p.gene_name, p.seq_length, p.sequence, "
            "p.has_structure, r.status AS reagent_status, r.error AS reagent_error "
            "FROM proteins p LEFT JOIN reagent_status r ON r.pid = p.pid "
            "WHERE p.pid IN ({}) ORDER BY p.pid".format(marks), conn, params=pids)
        df["aliases"] = [", ".join(aliases(pid, conn)) for pid in df["pid"]]
    finally:
        if own:
            conn.close()
    # a CRC collision is possible in principle; the sequence itself decides
    return df[df["sequence"] == seq].drop(columns=["sequence"]).reset_index(drop=True)


def _has_table(conn, name):
    """True when the table exists in this database."""
    return conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                        (name,)).fetchone() is not None


def aliases(pid, conn=None):
    """Other UniProt accessions carrying this protein's exact sequence (sequence_aliases)."""
    own = conn is None
    conn = conn or open_db()
    try:
        if not _has_table(conn, "sequence_aliases"):
            return []
        return [r[0] for r in conn.execute(
            "SELECT a.accession FROM sequence_aliases a JOIN proteins p ON p.crc64 = a.crc64 "
            "WHERE p.pid = ? AND a.accession NOT IN (p.id, COALESCE(p.accession, '')) "
            "ORDER BY a.accession", (pid,))]
    finally:
        if own:
            conn.close()


def _topology_model(conn):
    """'v2' when the database's topology came from the DeepTMHMM2 cache, else None."""
    row = conn.execute("SELECT value FROM meta WHERE key = 'topology_cache'").fetchone()
    try:
        return model_from_meta(json.loads(row[0])) if row else None
    except ValueError:
        # the stored copy is cut at 2000 characters; its first run still names the model
        return "v2" if row and '"model": "v2"' in row[0] else None


def topology_tool(conn):
    """(source key, version) of the database's topology predictor, e.g. ('DeepTMHMM2',
    'local 526f6c6'); version None when the stored meta does not name one."""
    if _topology_model(conn) != "v2":
        return source_for_model("v1"), None
    row = conn.execute("SELECT value FROM meta WHERE key = 'topology_cache'").fetchone()
    # the stored copy is cut at 2000 characters, so read the sha by pattern, not as JSON
    m = re.search(r'"v2_sha": "([0-9a-f]{7})', row[0]) if row else None
    return source_for_model("v2"), "local " + m.group(1) if m else None


def get_features(pid, tracks=None, conn=None):
    """Range features (domain / modification / topology / uniprot / hydrophobic_patch /
    secondary_structure). Topology rows stored before the DeepTMHMM / DeepTMHMM2 label split
    get their exact tool label (scripts/topology_labels.py)."""
    sql = "SELECT track, source, start, stop, description FROM features WHERE pid = ?"
    params = [pid]
    if tracks:
        sql += " AND track IN ({})".format(",".join("?" * len(tracks)))
        params += list(tracks)
    own = conn is None
    conn = conn or open_db()
    try:
        df = query(sql + " ORDER BY start", params, conn)
        model = _topology_model(conn)
    finally:
        if own:
            conn.close()
    is_topo = df["track"] == "topology"
    if model and is_topo.any():
        df.loc[is_topo, "source"] = df.loc[is_topo, "source"].map(
            lambda s: relabel_legacy(s, model))
    return df


def get_residues(pid, conn=None):
    """Per-residue tracks, unscaled, with the amino acid: pos, aa, conservation, ..."""
    own = conn is None
    conn = conn or open_db()
    try:
        seq = conn.execute("SELECT sequence FROM proteins WHERE pid = ?", (pid,)).fetchone()
        df = pd.read_sql_query("SELECT pos, conservation, hydrophobicity, plddt, rsasa, "
                               "struct_hydro FROM residues WHERE pid = ? ORDER BY pos",
                               conn, params=(pid,))
    finally:
        if own:
            conn.close()
    for col in ("conservation", "hydrophobicity", "plddt", "rsasa", "struct_hydro"):
        df[col] = df[col] / SCALE[col]
    if seq:
        df.insert(1, "aa", [seq[0][p - 1] if 0 < p <= len(seq[0]) else None for p in df["pos"]])
    return df


def config_hash(config):
    """Short, stable id of a scoring config (sha1 of its sorted JSON, 12 hex digits)."""
    return hashlib.sha1(json.dumps(config, sort_keys=True).encode()).hexdigest()[:12]


def get_scores(pid, conn=None, config=None, with_reagents=True):
    """Tag-site scores per residue, computed now from the database by the app's own scorer.

    Scores are not stored: a stored copy went stale on every scores.config.json change.
    This exports the protein as an ordinary run folder (proteome_export, into a temporary
    directory) and runs utils.scoring.score_tag_sites on it, which is what the app does when
    it loads precomputed results. The result is deterministic: the same database, config
    and environment give an identical frame, across processes and hash seeds.

    config: a scoring config (default: the current scores.config.json).
    with_reagents: score with the protein's designed guides and splice distances, as the
    app does. False leaves near_guide / not_near_splice missing and is faster.

    Returns the scorer's frame with a `pos` column (1-based): one column per criterion
    (True/False, a graded value, or None when its data is missing), then score, masked and
    guide_distance. df.attrs records config_hash and db, so a result says what made it.
    """
    import contextlib
    import io
    import tempfile

    import proteome_export
    from config import RESULTS_TYPE_DICT
    from utils.results import load_data_from_json, load_reagents_df, load_run_metadata
    from utils.scoring import load_scoring_config, score_tag_sites

    config = config if config is not None else load_scoring_config()
    own = conn is None
    conn = conn or open_db()
    try:
        db = conn.execute("PRAGMA database_list").fetchone()[2]
        with tempfile.TemporaryDirectory(prefix="tagsites_scores_") as tmp, \
                contextlib.redirect_stdout(io.StringIO()):
            run_json_path = proteome_export.prepare_run(pid, tmp, conn=conn)
            proteome_export.export_analysis(pid, tmp, conn=conn, render_alignment=False)
            if with_reagents:
                proteome_export.export_reagents(pid, tmp, conn=conn, with_arms=False)
            with open(run_json_path) as f:
                run_json = json.load(f)
            aa_df, range_df, _alns, _isos = load_data_from_json(run_json, RESULTS_TYPE_DICT)
            meta = load_run_metadata(run_json)
            reagents_df = load_reagents_df(run_json) if with_reagents else None
            df = score_tag_sites(aa_df, range_df, meta.get("query_seq", ""), reagents_df,
                                 config)
    finally:
        if own:
            conn.close()
    df = df.reset_index()
    df.attrs.update(config_hash=config_hash(config), db=db)
    return df


def get_sites(pid, conn=None):
    """Published tag sites for a protein, from curated_sites.

    Suggested sites are deliberately NOT stored: they follow the scoring config and the region
    rules, so a stored copy goes stale on every change to either. The app recomputes them from
    the scores frame on load (utils.scoring.pick_suggested_sites).
    """
    return query("SELECT pos, gene, allele, verified, note FROM curated_sites WHERE pid = ? "
                 "ORDER BY pos", (pid,), conn)


def get_wormtagdb(wb_gene, conn=None):
    """FP tag records of a WormBase gene: strain, allele, fluor, location, residue (internal only)."""
    return query("SELECT * FROM wormtagdb WHERE wb_gene = ? ORDER BY tag_location, allele",
                 (wb_gene,), conn)


def get_isoforms(pid, conn=None):
    """Isoforms with their present / skipped / insert spans."""
    isos = query("SELECT * FROM isoforms WHERE pid = ? ORDER BY iso_idx", (pid,), conn)
    spans = query("SELECT iso_idx, kind, start, stop, length FROM isoform_spans WHERE pid = ?",
                  (pid,), conn)
    return isos, spans


def get_status(pid, conn=None):
    """The last batch-run status of each task for a protein."""
    return query("SELECT * FROM run_status WHERE pid = ?", (pid,), conn)


def get_reagents(pid, residue_index=None, conn=None):
    """Reagent rows (one per residue x guide) without arms; see regenerate_arms()."""
    sql = """SELECT s.residue_index, i.amino_acid, i.insert_pos, i.exon_index, i.is_split_codon,
                    i.dist_to_5p_splice, i.dist_to_3p_splice, g.gid, g.strand AS guide_strand,
                    g.spacer, g.pam_seq, g.pam_fwd_start, g.cut_pos, s.distance, s.pam_in_arm,
                    s.recut_block_method, e.text AS mutation_desc, g.rs3_score,
                    g.rs3_percentile, g.offtarget_count, g.offtarget_identical,
                    g.offtarget_status, g.offtarget_detail
             FROM site_guides s
             JOIN guides g ON g.gid = s.gid
             JOIN insertion_sites i ON i.pid = s.pid AND i.residue_index = s.residue_index
             LEFT JOIN edits e ON e.edit_id = s.edit_id
             WHERE s.pid = ?"""
    params = [pid]
    if residue_index is not None:
        sql += " AND s.residue_index = ?"
        params.append(residue_index)
    return query(sql + " ORDER BY s.residue_index, s.distance", params, conn)


def get_genotyping(pid, conn=None):
    """Genotyping primer pairs, one row per residue x amplicon_type."""
    return query("SELECT * FROM genotyping_primers WHERE pid = ? ORDER BY residue_index",
                 (pid,), conn)


def load_region(pid, conn=None):
    """The gene region a protein's reagents were designed on, with its frame lookup.

    Returns {"dna", "cds_df", "frame_lookup", "transcript_id", "chrom", "start", "stop",
    "strand", "flank_5p", "flank_3p"}. The flank is clipped at chromosome ends, so max() of
    the stored sides reproduces the region the design used.
    """
    from crispr_util import build_frame_lookup
    from genome_regions import get_transcript_region

    own = conn is None
    conn = conn or open_db()
    try:
        reg = conn.execute("SELECT transcript_id, flank_5p, flank_3p FROM regions WHERE pid = ?",
                           (pid,)).fetchone()
    finally:
        if own:
            conn.close()
    if reg is None:
        raise KeyError("no region stored for pid={}".format(pid))
    region = get_transcript_region(reg[0], flank=max(reg[1], reg[2]))
    region["transcript_id"] = reg[0]
    region["frame_lookup"] = build_frame_lookup(region["cds_df"], region["dna"])
    return region


def _arms(region, insert_pos, strand, pam_fwd_start, method, arm_length, pam, mutated=None):
    """The four arm strings for one site x guide; mutated caches the PAM-disrupted genome."""
    from crispr_util import disrupt_pam
    from design_tag_reagents import _case_arm

    dna, frame_lookup = region["dna"], region["frame_lookup"]
    left_start = max(0, insert_pos - arm_length)
    right_end = min(len(dna), insert_pos + arm_length)
    left_raw, right_raw = dna[left_start:insert_pos], dna[insert_pos:right_end]
    left, right = left_raw, right_raw
    # an insertion inside the seed already blocks re-cutting; every other method edits the PAM
    if method != "insertion":
        key = (strand, pam_fwd_start)
        if mutated is not None and key in mutated:
            seq = mutated[key]
        else:
            seq = disrupt_pam(dna, pam, pam_fwd_start, strand, frame_lookup,
                              seed_len=SEED_LEN)[0]
            if mutated is not None:
                mutated[key] = seq
        left, right = seq[left_start:insert_pos], seq[insert_pos:right_end]
    return {"left_arm": _case_arm(left, left_start, frame_lookup),
            "right_arm": _case_arm(right, insert_pos, frame_lookup),
            "left_arm_wt": _case_arm(left_raw, left_start, frame_lookup),
            "right_arm_wt": _case_arm(right_raw, insert_pos, frame_lookup)}


def regenerate_arms(pid, residue_index, gid, conn=None, arm_length=ARM_LENGTH, pam=PAM):
    """Rebuild left_arm / right_arm / left_arm_wt / right_arm_wt for one residue x guide.

    The database stores no arms. They are recomputed from the genome with the same
    deterministic functions design_reagents uses: the gene region (transcript + stored
    flank), then disrupt_pam for the stored guide, then exon/intron casing.
    """
    own = conn is None
    conn = conn or open_db()
    try:
        site = conn.execute("SELECT insert_pos FROM insertion_sites WHERE pid = ? AND "
                            "residue_index = ?", (pid, residue_index)).fetchone()
        guide = conn.execute("SELECT strand, pam_fwd_start FROM guides WHERE gid = ?",
                             (gid,)).fetchone()
        method = conn.execute("SELECT recut_block_method FROM site_guides WHERE pid = ? AND "
                              "residue_index = ? AND gid = ?",
                              (pid, residue_index, gid)).fetchone()
        if not (site and guide and method):
            raise KeyError("no reagent for pid={} residue={} gid={}".format(pid, residue_index, gid))
        region = load_region(pid, conn)
    finally:
        if own:
            conn.close()
    return _arms(region, site[0], guide[0], guide[1], method[0], arm_length, pam)


def regenerate_all_arms(pid, reagents, region=None, conn=None, arm_length=ARM_LENGTH, pam=PAM):
    """The four arm columns for every row of get_reagents(pid), as a DataFrame aligned to it.

    One region load and one PAM-disrupted genome per guide, shared across its sites.
    """
    own = conn is None
    conn = conn or open_db()
    try:
        region = region or load_region(pid, conn)
        insert_pos = dict(conn.execute("SELECT residue_index, insert_pos FROM insertion_sites "
                                       "WHERE pid = ?", (pid,)).fetchall())
    finally:
        if own:
            conn.close()
    mutated, rows = {}, []
    for r in reagents.itertuples():
        rows.append(_arms(region, insert_pos[r.residue_index], r.guide_strand, r.pam_fwd_start,
                          r.recut_block_method, arm_length, pam, mutated))
    return pd.DataFrame(rows, index=reagents.index,
                        columns=["left_arm", "right_arm", "left_arm_wt", "right_arm_wt"])


def _summary(pid, conn):
    """A printable one-protein summary for the lookup command."""
    feats = get_features(pid, conn=conn)
    lines = []
    if not feats.empty:
        counts = feats.groupby("track").size().to_dict()
        lines.append("  features: " + ", ".join("{} {}".format(k, v) for k, v in counts.items()))
    sites = get_sites(pid, conn=conn)
    if not sites.empty:
        lines.append("  published tag sites: " + ", ".join(
            "{} ({})".format(r.pos, r.allele or "no allele") for r in sites.itertuples()))
    status = get_status(pid, conn=conn)
    if not status.empty:
        lines.append("  last run: {}".format(status.iloc[0]["status"]))
    n_res = conn.execute("SELECT COUNT(*) FROM site_guides WHERE pid = ?", (pid,)).fetchone()[0]
    if n_res:
        lines.append("  reagents: {} residue x guide rows".format(n_res))
    return lines


def main(argv=None):
    """CLI: `lookup <term>`, `sql "<query>"` or `export <term> <out_dir>`."""
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--db", default=None, help="database path (default: batch.config.json)")
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("lookup", help="find proteins by name and summarise them").add_argument("term")
    sub.add_parser("sql", help="run a SELECT").add_argument("statement")
    exp = sub.add_parser("export", help="write one protein as a run folder the app can load")
    exp.add_argument("term")
    exp.add_argument("out_dir")
    args = p.parse_args(argv)
    conn = open_db(args.db)
    if args.cmd == "sql":
        print(query(args.statement, conn=conn).to_string(index=False))
        return
    found = find_protein(args.term, conn=conn)
    if args.cmd == "export":
        from proteome_export import export_run

        # an exact id wins over accession matches (isoforms share their canonical accession)
        exact = found[found["id"].str.lower() == args.term.lower()]
        found = exact if len(exact) == 1 else found
        if len(found) != 1:
            sys.exit("{} proteins match {!r}; use an exact id".format(len(found), args.term))
        print(export_run(int(found.iloc[0]["pid"]), args.out_dir, conn=conn))
        return
    if found.empty:
        print("no protein matches {!r}".format(args.term))
        return
    for r in found.itertuples():
        print("{} [{}] {} {} aa{}".format(r.id, r.kind, r.gene_name or "", r.seq_length,
                                         "" if r.has_structure else " (no structure)"))
        print("\n".join(_summary(r.pid, conn)))


if __name__ == "__main__":
    main()
