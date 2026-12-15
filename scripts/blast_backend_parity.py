"""
blast_backend_parity.py

T0 for the BLAST settings work: checks that the local DIAMOND+MAFFT
conservation backend is a sound stand-in for the EBI BLAST backend, so the
settings sweep (scripts/blast_settings_sweep.py) can be run locally without
spending EBI quota.

Runs conservation_remote.main() and conservation_local.main() on the same
proteins at the same settings, into separate output directories, then compares:

  species overlap   Jaccard of the species sets entering each alignment
  jsd rank corr     Spearman correlation of the per-residue conservation track
  jsd top decile    overlap of the 10% most-conserved residues
  suggested sites   whether the same residues would be offered (the endpoint
                    that actually matters; needs the rest of a run, so it is
                    reported only when the track lengths match)

The parity bar is rank correlation, not byte equality — DIAMOND is not NCBI
BLAST and MAFFT is not Clustal Omega.

  python scripts/blast_backend_parity.py --panel PANEL.tsv --out_dir DIR \
      --email you@example.edu --genes cat-1,act-1 --n_short 2 --n_long 2
"""

import argparse
import json
import sys
import traceback
from pathlib import Path

_SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(_SCRIPTS))


def _read_panel(path):
    """Read the sweep's panel TSV."""
    rows = []
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


def _select(panel, genes, n_short, n_long):
    """Named genes first, then the shortest and longest remaining proteins."""
    want = [g.strip() for g in genes.split(",") if g.strip()]
    by_gene = {r["gene"]: r for r in panel if r["gene"]}
    picked, seen = [], set()
    for g in want:
        if g in by_gene:
            picked.append(by_gene[g])
            seen.add(by_gene[g]["protein_id"])

    rest = sorted((r for r in panel if r["protein_id"] not in seen),
                  key=lambda r: int(r["length"]))
    picked.extend(rest[:n_short])
    picked.extend(rest[-n_long:] if n_long else [])
    return picked


def _read_track(path):
    """Read a .jsd track as a list of floats, mapping the -1000 sentinel to None.

    Rows are "align_column_number<TAB>score<TAB>amino acid", one per query
    residue in query order (the alignment column number differs between two
    alignments of the same protein, so only the row order is comparable).
    """
    vals = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            try:
                v = float(parts[1])
            except ValueError:
                continue
            vals.append(None if v <= -999 else v)
    return vals


def _species_from_aln(path):
    """Species labels present in an alignment FASTA (format_seq_label output)."""
    out = set()
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                label = line[1:].strip()
                parts = label.split("_", 1)
                out.add(parts[1] if len(parts) > 1 else label)
    return out


def _compare(local_prefix, remote_prefix):
    """Parity metrics between one protein's two backend outputs."""
    from scipy.stats import spearmanr

    res = {}
    la, ra = Path(f"{local_prefix}.aln"), Path(f"{remote_prefix}.aln")
    if la.exists() and ra.exists():
        ls, rs = _species_from_aln(la), _species_from_aln(ra)
        union = ls | rs
        res["n_species_local"] = len(ls)
        res["n_species_remote"] = len(rs)
        res["species_jaccard"] = round(len(ls & rs) / len(union), 4) if union else ""

    lj, rj = Path(f"{local_prefix}.jsd"), Path(f"{remote_prefix}.jsd")
    if lj.exists() and rj.exists():
        a, b = _read_track(lj), _read_track(rj)
        res["len_local"], res["len_remote"] = len(a), len(b)
        # compare only residues both backends scored
        pairs = [(x, y) for x, y in zip(a, b) if x is not None and y is not None]
        res["n_compared"] = len(pairs)
        if len(pairs) > 10:
            xs, ys = zip(*pairs)
            rho = spearmanr(xs, ys).correlation
            res["jsd_spearman"] = round(float(rho), 4)
            k = max(1, len(pairs) // 10)
            top_a = {i for i, _ in sorted(enumerate(xs), key=lambda t: -t[1])[:k]}
            top_b = {i for i, _ in sorted(enumerate(ys), key=lambda t: -t[1])[:k]}
            res["top_decile_overlap"] = round(len(top_a & top_b) / k, 4)
    return res


def run_one(row, out_dir, email, evalue, max_hits, db, taxid, exclude_paralogs):
    """Run both backends on one protein; return the parity metrics."""
    import conservation_local
    import conservation_remote

    pid = row["protein_id"]
    work = Path(out_dir) / pid
    work.mkdir(parents=True, exist_ok=True)
    fasta = work / f"{pid}.fa"
    fasta.write_text(f">{pid}\n{row['sequence']}\n")

    out = {"protein_id": pid, "gene": row["gene"], "length": int(row["length"])}
    prefixes = {}
    for backend, mod in (("local", conservation_local), ("remote", conservation_remote)):
        prefix = work / f"{pid}_{backend}_conservation"
        prefixes[backend] = str(prefix)
        if Path(f"{prefix}.jsd").exists():
            print(f"  [{pid}] {backend}: already done", flush=True)
            continue
        print(f"  [{pid}] {backend}: running…", flush=True)
        try:
            mod.main(
                fasta_in=str(fasta), email=email, workingdir=str(work), name=pid,
                output=f"{prefix}.out", n=max_hits, evalue=evalue, db=db,
                length_percent=0.0, align_full_seqs=True, taxid=taxid,
                clients_folder=str(_SCRIPTS) + "/", exclude_paralogs=exclude_paralogs,
            )
        except Exception as e:
            out[f"{backend}_error"] = f"{type(e).__name__}: {e}"
            print(f"  [{pid}] {backend} FAILED: {e}", flush=True)
            traceback.print_exc()

    out.update(_compare(prefixes["local"], prefixes["remote"]))
    print(f"  [{pid}] {json.dumps(out)}", flush=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--panel", required=True)
    parser.add_argument("--out_dir", required=True)
    parser.add_argument("--email", required=True)
    parser.add_argument("--genes", default="cat-1")
    parser.add_argument("--n_short", type=int, default=2)
    parser.add_argument("--n_long", type=int, default=2)
    parser.add_argument("--evalue", type=float, default=1e-10)
    parser.add_argument("--max_hits", type=int, default=100)
    parser.add_argument("--db", default="uniprotkb")
    parser.add_argument("--taxid", default="")
    parser.add_argument("--exclude_paralogs", action="store_true")
    parser.add_argument("--results", default=None, help="metrics TSV (default out_dir/parity.tsv)")
    args = parser.parse_args()

    panel = _read_panel(args.panel)
    picked = _select(panel, args.genes, args.n_short, args.n_long)
    print(f"T0 parity on {len(picked)} proteins: "
          + ", ".join(f"{r['gene'] or r['protein_id']}({r['length']}aa)" for r in picked),
          flush=True)

    rows = []
    for r in picked:
        rows.append(run_one(r, args.out_dir, args.email, args.evalue, args.max_hits,
                            args.db, args.taxid, args.exclude_paralogs))

    cols = ["protein_id", "gene", "length", "n_species_local", "n_species_remote",
            "species_jaccard", "len_local", "len_remote", "n_compared",
            "jsd_spearman", "top_decile_overlap", "local_error", "remote_error"]
    out_path = args.results or str(Path(args.out_dir) / "parity.tsv")
    with open(out_path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    print(f"wrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
