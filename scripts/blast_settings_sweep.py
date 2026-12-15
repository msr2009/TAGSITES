"""
blast_settings_sweep.py

Measures how the BLAST/conservation search settings (database, e-value,
max_hits, paralog handling) change the ortholog set a protein gets — using the
local DIAMOND backend so no EBI quota is spent.

The expensive part (the search) is done ONCE per protein at the loosest
setting: e-value 1000, max_target_seqs 1000, every configured database,
--ultra-sensitive. Every grid cell is then evaluated by filtering that cached
hit list, which is exactly equivalent to re-searching as long as the cap did
not truncate the raw result — reported per protein/database as `cap_hit` so
that assumption is measured rather than assumed.

E-values are drawn from the fixed ladder EBI's ncbiblast `exp` parameter
accepts, so a conclusion here transfers to the remote backend unchanged.

Subcommands
-----------
  panel   pick a length-binned protein panel out of the proteome database
  search  run the one loose DIAMOND search per panel protein, cache raw hits
  sweep   evaluate the setting grid against the cache, write a metrics TSV

  python scripts/blast_settings_sweep.py panel  --out PANEL.tsv --per_bin 5
  python scripts/blast_settings_sweep.py search --panel PANEL.tsv --cache DIR
  python scripts/blast_settings_sweep.py sweep  --panel PANEL.tsv --cache DIR \
      --out metrics.tsv
"""

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

_SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(_SCRIPTS))

from Bio.SeqUtils.CheckSum import crc64

# the e-value ladder EBI's ncbiblast `exp` parameter accepts; the sweep stays on
# it so a setting chosen here can actually be entered in the app
EBI_EVALUES = [1e-200, 1e-100, 1e-50, 1e-10, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1.0]

# the loose search every grid cell is filtered out of
SEARCH_EVALUE = 1000.0
SEARCH_MAX_TARGETS = 1000

LENGTH_BINS = [(0, 100), (100, 300), (300, 700), (700, 10 ** 6)]


def _cache_path(cache_dir, seq):
    """Raw-hit cache file for one sequence, keyed by CRC64 like the batch presearch."""
    return Path(cache_dir) / f"{crc64(seq)}.json"


def pick_panel(per_bin, out_path, seed=0):
    """Sample per_bin proteins from each length bin of the proteome database."""
    import random

    import proteome_db

    random.seed(seed)
    df = proteome_db.query(
        "SELECT id AS protein_id, gene_name AS gene, accession, sequence FROM proteins "
        "WHERE sequence IS NOT NULL AND length(sequence) > 30 AND kind = 'uniprot'"
    )
    rows = df.to_dict("records")
    # bucket by length, then sample within each bucket
    buckets = {b: [] for b in LENGTH_BINS}
    for r in rows:
        n = len(r["sequence"])
        for lo, hi in LENGTH_BINS:
            if lo <= n < hi:
                buckets[(lo, hi)].append(r)
                break

    picked = []
    for b in LENGTH_BINS:
        pool = buckets[b]
        picked.extend(random.sample(pool, min(per_bin, len(pool))))

    with open(out_path, "w") as f:
        f.write("protein_id\tgene\taccession\tlength\tsequence\n")
        for r in picked:
            f.write("{}\t{}\t{}\t{}\t{}\n".format(
                r["protein_id"], r["gene"] or "", r["accession"] or "",
                len(r["sequence"]), r["sequence"]))
    print(f"wrote {len(picked)} proteins to {out_path}")
    return picked


def read_panel(panel_path):
    """Read a panel TSV written by pick_panel()."""
    out = []
    with open(panel_path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            out.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return out


def run_search(panel, cache_dir, threads, force=False):
    """One loose DIAMOND search per panel protein; cache the raw merged hit list.

    Queries not already cached are searched together in a single DIAMOND call
    per database, since database setup dominates a per-protein call.
    """
    import conservation_local

    Path(cache_dir).mkdir(parents=True, exist_ok=True)
    todo = [p for p in panel if force or not _cache_path(cache_dir, p["sequence"]).exists()]
    if not todo:
        print("every panel protein is already cached")
        return

    db_entries = []
    for entry in conservation_local._load_search_databases():
        entry = dict(entry)
        # override the configured per-database floors: search loose, filter later
        entry["evalue"] = SEARCH_EVALUE
        entry["max_target_seqs"] = SEARCH_MAX_TARGETS
        db_entries.append(entry)

    print(f"searching {len(todo)} proteins against "
          f"{', '.join(e['name'] for e in db_entries)} (threads={threads})")

    with tempfile.TemporaryDirectory() as tmpdir:
        query_fasta = Path(tmpdir) / "panel.fa"
        with open(query_fasta, "w") as f:
            for p in todo:
                f.write(f">{p['protein_id']}\n{p['sequence']}\n")
        by_query = conservation_local._run_diamond_blastp_by_query(
            query_fasta, db_entries, SEARCH_EVALUE, tmpdir, threads)

    for p in todo:
        hits = by_query.get(p["protein_id"], [])
        with open(_cache_path(cache_dir, p["sequence"]), "w") as f:
            json.dump({"protein_id": p["protein_id"], "hits": hits}, f)
        print(f"  {p['protein_id']} ({p['gene']}): {len(hits)} raw hits")


def _metrics(raw_hits, seq, evalue, max_hits, exclude_paralogs, length_percent):
    """Grid-cell metrics for one filtered hit set."""
    from blast_orthologs import group_hits_by_species

    if not raw_hits:
        return None
    query_species = raw_hits[0]["hit_os"]
    grouped = group_hits_by_species(raw_hits, query_species, len(seq), evalue,
                                    length_percent, exclude_paralogs, max_hits)

    flat = [h for sp in grouped for h in grouped[sp]]
    species = {sp for sp in grouped if grouped[sp]}
    genera = {sp.split()[0] for sp in species if sp}
    same_species = len(grouped.get(query_species, []))
    identities = sorted(h["identity"] for h in flat)
    evalues = [h["evalue"] for h in flat]

    return {
        "n_hits": len(flat),
        "n_species": len(species),
        "n_genera": len(genera),
        "n_same_species": same_species,
        "frac_same_species": round(same_species / len(flat), 4) if flat else 0.0,
        "best_evalue": min(evalues) if evalues else "",
        "median_identity": identities[len(identities) // 2] if identities else "",
        "has_human": int(any(sp.startswith("Homo sapiens") for sp in species)),
        "n_nonnematode_genera": len(genera - {"Caenorhabditis", "Pristionchus",
                                              "Heterorhabditis", "Strongyloides"}),
    }


def run_sweep(panel, cache_dir, out_path, evalues, max_hits_grid, length_percent):
    """Evaluate the setting grid against the cached raw hits; write a metrics TSV."""
    cols = ["protein_id", "gene", "length", "db", "evalue", "max_hits",
            "exclude_paralogs", "raw_hits", "cap_hit", "n_hits", "n_species",
            "n_genera", "n_same_species", "frac_same_species", "best_evalue",
            "median_identity", "has_human", "n_nonnematode_genera"]

    n_rows = 0
    with open(out_path, "w") as out:
        out.write("\t".join(cols) + "\n")
        for p in panel:
            cache_file = _cache_path(cache_dir, p["sequence"])
            if not cache_file.exists():
                print(f"  skipping {p['protein_id']}: not searched yet")
                continue
            with open(cache_file) as f:
                all_hits = json.load(f)["hits"]

            # the "db" axis is a post-hoc subset of the cached hits by source database
            db_names = sorted({h.get("source_db", "?") for h in all_hits})
            db_subsets = {name: [h for h in all_hits if h.get("source_db") == name]
                          for name in db_names}
            db_subsets["both"] = all_hits

            for db_name, subset in db_subsets.items():
                subset = sorted(subset, key=lambda h: float(h["hit_hsps"][0]["hsp_expect"]))
                # a database whose raw hits hit the request cap may be truncated,
                # so its looser cells are lower bounds rather than exact
                cap_hit = int(db_name != "both"
                              and len(subset) >= SEARCH_MAX_TARGETS)
                for ev in evalues:
                    for mh in max_hits_grid:
                        for excl in (False, True):
                            m = _metrics(subset, p["sequence"], ev, mh, excl, length_percent)
                            if m is None:
                                continue
                            row = {"protein_id": p["protein_id"], "gene": p["gene"],
                                   "length": p["length"], "db": db_name, "evalue": ev,
                                   "max_hits": mh, "exclude_paralogs": int(excl),
                                   "raw_hits": len(subset), "cap_hit": cap_hit, **m}
                            out.write("\t".join(str(row[c]) for c in cols) + "\n")
                            n_rows += 1
    print(f"wrote {n_rows} rows to {out_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_panel = sub.add_parser("panel", help="pick a length-binned protein panel")
    p_panel.add_argument("--out", required=True)
    p_panel.add_argument("--per_bin", type=int, default=5)
    p_panel.add_argument("--seed", type=int, default=0)

    p_search = sub.add_parser("search", help="run the loose DIAMOND search, cache hits")
    p_search.add_argument("--panel", required=True)
    p_search.add_argument("--cache", required=True)
    p_search.add_argument("--threads", type=int, default=8)
    p_search.add_argument("--force", action="store_true")

    p_sweep = sub.add_parser("sweep", help="evaluate the setting grid from the cache")
    p_sweep.add_argument("--panel", required=True)
    p_sweep.add_argument("--cache", required=True)
    p_sweep.add_argument("--out", required=True)
    p_sweep.add_argument("--evalues", type=str, default="",
                         help="comma-separated; default is the EBI ladder")
    p_sweep.add_argument("--max_hits", type=str, default="100,250,500,1000")
    p_sweep.add_argument("--length", type=float, default=0.0,
                         help="min hit length as a fraction of query (0 = off)")

    args = parser.parse_args()

    if args.cmd == "panel":
        pick_panel(args.per_bin, args.out, args.seed)
        return

    panel = read_panel(args.panel)

    if args.cmd == "search":
        run_search(panel, args.cache, args.threads, args.force)
    elif args.cmd == "sweep":
        evalues = ([float(x) for x in args.evalues.split(",")] if args.evalues
                   else EBI_EVALUES)
        max_hits_grid = [int(x) for x in args.max_hits.split(",")]
        run_sweep(panel, args.cache, args.out, evalues, max_hits_grid, args.length)


if __name__ == "__main__":
    main()
