"""
deeptmhmm2_benchmark.py

Standard-library helpers for the DeepTMHMM2 recompute (docs/DEEPTMHMM2_RECOMPUTE_PLAN.md),
runnable under the DeepTMHMM2 env's python on the GPU host. scripts/deeptmhmm2_gpu.sh calls
every subcommand; each one also works alone.

    sample    names file for the estimate / benchmark: N random proteome sequences plus every
              sequence whose UniProt entry has a Transit peptide (only ~121 in worm, so a random
              sample alone would hold about one), and the UniProt truth table for them
    genes     names file for given gene names (smoke test: frh-1 fdx-2 nlg-1)
    show      print the cached regions for a names file
    estimate  per-protein / per-residue time, peak VRAM, cache size, projected full-run time
    compare   v1 vs v2 (TM count, signal call), v2 vs UniProt (transit / signal peptide), and
              cuda vs cpu (identical region lists)

UniProt features come from the proteome database (opened read-only and immutable, safe on the
network volume), joined to the FASTA by exact sequence. Most worm UniProt signal / TM / transit
annotations are "(predicted)", so the comparison measures agreement with UniProt, not accuracy.
A UniProt transit peptide stored as 1-1 has an unknown end and is left out of length offsets.
"""

import gzip
import json
import random
import sqlite3
import statistics
import sys
from argparse import ArgumentParser
from pathlib import Path

_REPO = Path(__file__).resolve().parent.parent
_DEFAULT_DB = _REPO / "data" / "runs" / "proteome_v1" / "proteome.sqlite3"
# expected smoke-test calls (BioLib DeepTMHMM2 0.0.18 on the same proteins)
_SMOKE_EXPECTED = {"frh-1": ("transit_peptide", 1, 15), "fdx-2": ("transit_peptide", 1, 38),
                   "nlg-1": ("signal", 1, 17)}


def read_fasta(path):
    """[(name, sequence)] from a (optionally gzipped) FASTA, name = first header token."""
    opener = gzip.open if str(path).endswith(".gz") else open
    records, name, chunks = [], None, []
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def open_db(path):
    """Read-only, immutable connection (no locking, so the network volume is safe)."""
    return sqlite3.connect(f"file:{path}?immutable=1", uri=True)


def uniprot_truth(db_path):
    """{sequence: {"gene", "tp": [(s, e)], "sp": [(s, e)], "tm": n}} from UniProt features."""
    conn = open_db(db_path)
    truth = {}
    rows = conn.execute(
        "SELECT p.sequence, p.gene_name, f.start, f.stop, f.description FROM features f "
        "JOIN proteins p USING (pid) WHERE f.track = 'uniprot' AND ("
        "f.description LIKE 'Transit peptide%' OR f.description LIKE 'Signal peptide%' OR "
        "f.description LIKE 'Transmembrane: Helical%')")
    for seq, gene, start, stop, desc in rows:
        entry = truth.setdefault(seq, {"gene": gene, "tp": [], "sp": [], "tm": 0})
        # each feature kind goes to its own slot; TM helices are only counted
        if desc.startswith("Transit"):
            entry["tp"].append((start, stop))
        elif desc.startswith("Signal"):
            entry["sp"].append((start, stop))
        else:
            entry["tm"] += 1
    conn.close()
    return truth


def sequences_by_gene(db_path, genes):
    """{gene: [sequence, ...]} for the given gene names."""
    conn = open_db(db_path)
    marks = ",".join("?" * len(genes))
    out = {}
    for gene, seq in conn.execute(
            f"SELECT gene_name, sequence FROM proteins WHERE gene_name IN ({marks})", genes):
        out.setdefault(gene, []).append(seq)
    conn.close()
    return out


def read_names(path):
    """Names from a names file (first column, # comments skipped)."""
    out = []
    for line in Path(path).read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            out.append(line.split()[0])
    return out


def read_regions(cache_dir, name):
    """[(region, start, stop)] from a cache file, or None when it is absent."""
    path = Path(cache_dir) / f"{name}_topology.txt"
    if not path.exists():
        return None
    regions = []
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        if len(fields) >= 4:
            regions.append((fields[3], int(fields[1]), int(fields[2])))
    return regions


def cmd_sample(args):
    """Write the sample names file and its UniProt truth table."""
    records = read_fasta(args.fasta)
    truth = uniprot_truth(args.db)
    rng = random.Random(args.seed)
    seen, unique = set(), []
    # one name per distinct sequence, so isoform duplicates do not count twice
    for name, seq in records:
        if seq not in seen:
            seen.add(seq)
            unique.append((name, seq))
    with_tp = [(n, s) for n, s in unique if truth.get(s, {}).get("tp")]
    others = [(n, s) for n, s in unique if not truth.get(s, {}).get("tp")]
    picked = with_tp + rng.sample(others, min(args.n, len(others)))
    out = Path(args.out)
    out.write_text("".join(f"{n}\n" for n, _ in picked))
    # the cpu-comparison subset mixes transit-peptide and random proteins
    cmp = rng.sample(with_tp, min(args.cmp_n // 2, len(with_tp)))
    cmp += rng.sample(picked[len(with_tp):], min(args.cmp_n - len(cmp), len(picked) - len(with_tp)))
    Path(args.cmp_out).write_text("".join(f"{n}\n" for n, _ in cmp))
    with open(args.truth, "w") as f:
        print("name\tgene\tlength\tuniprot_tp\tuniprot_sp\tuniprot_tm", file=f)
        for name, seq in picked:
            t = truth.get(seq, {"gene": "", "tp": [], "sp": [], "tm": 0})
            spans = [",".join(f"{s}-{e}" for s, e in t[k]) for k in ("tp", "sp")]
            print(f"{name}\t{t['gene'] or ''}\t{len(seq)}\t{spans[0]}\t{spans[1]}\t{t['tm']}",
                  file=f)
    print(f"[sample] {len(picked)} names ({len(with_tp)} with a UniProt transit peptide, "
          f"{len(picked) - len(with_tp)} random) -> {out}; cpu subset {len(cmp)} -> {args.cmp_out}")


def cmd_genes(args):
    """Write the FASTA names whose sequence belongs to the given genes."""
    by_gene = sequences_by_gene(args.db, args.genes)
    wanted = {seq: gene for gene, seqs in by_gene.items() for seq in seqs}
    names = [(n, wanted[s]) for n, s in read_fasta(args.fasta) if s in wanted]
    Path(args.out).write_text("".join(f"{n}\t{g}\n" for n, g in names))
    missing = sorted(set(args.genes) - {g for _, g in names})
    print(f"[genes] {len(names)} names -> {args.out}" + (f"; not found: {missing}" if missing else ""))


def cmd_show(args):
    """Print cached regions per name; with --check, compare the smoke genes to BioLib's calls."""
    hit = {}
    for line in Path(args.names).read_text().splitlines():
        fields = line.split("\t")
        name, gene = fields[0], (fields[1] if len(fields) > 1 else "")
        regions = read_regions(args.cache_dir, name)
        shown = "MISSING" if regions is None else ", ".join(
            f"{r}{'' if r in ('inside', 'outside') else f' {s}-{e}'}" for r, s, e in regions)
        print(f"{name}\t{gene}\t{shown}")
        expected = _SMOKE_EXPECTED.get(gene)
        # a gene passes when any isoform carries the segment (short nlg-1 isoforms have no SP)
        if expected:
            hit[gene] = hit.get(gene, False) or (regions is not None and expected in regions)
    if args.check:
        bad = sorted(g for g in _SMOKE_EXPECTED if not hit.get(g))
        for g in bad:
            r, s, e = _SMOKE_EXPECTED[g]
            print(f"  ** {g}: no isoform has {r} {s}-{e}")
        print(f"[show] smoke check: {'OK' if not bad else f'{len(bad)} gene(s) differ'}")
        if bad:
            sys.exit(1)


def _dir_bytes(cache_dir, names):
    """Disk bytes allocated to the cache files for these names (blocks, not lengths:
    each small file takes a whole block)."""
    total = 0
    for n in names:
        for suffix in ("_topology.txt", "_type.json"):
            p = Path(cache_dir) / f"{n}{suffix}"
            if p.exists():
                st = p.stat()
                total += getattr(st, "st_blocks", 0) * 512 or st.st_size
    return total


def _peak_vram(log_path):
    """Peak used MiB from an nvidia-smi --format=csv,noheader,nounits log, or None."""
    try:
        values = [int(v.split(",")[0]) for v in Path(log_path).read_text().split("\n")
                  if v.strip() and v.split(",")[0].strip().isdigit()]
    except OSError:
        return None
    return max(values) if values else None


def cmd_estimate(args):
    """Report time per protein / residue, peak VRAM, cache size and the full-run projection."""
    meta = json.loads((Path(args.cache_dir) / "_meta.json").read_text())
    run = meta["runs"][-1]
    names = read_names(args.names)
    records = read_fasta(args.fasta)
    n, wall, res = run.get("n_predicted", 0), run.get("wall_seconds", 0), run.get("n_residues", 0)
    total_res = sum(len(s) for _, s in records)
    per_res = wall / res if res else float("nan")
    size = _dir_bytes(args.cache_dir, names)
    vram = _peak_vram(args.vram_log) if args.vram_log else None
    lines = [
        "# DeepTMHMM2 estimate",
        "",
        f"- host / gpu: {run.get('host')} / {run.get('gpu') or 'none'} "
        f"(device {run.get('requested_device', run.get('device'))}, {run.get('threads')} threads)",
        f"- DeepTMHMM2 SHA: {run.get('v2_sha') or 'unset'}",
        f"- sample: {n} predicted, {run.get('n_failed', 0)} failed, {res} residues, {wall:.0f} s",
        f"- per protein: {wall / max(n, 1):.2f} s; per 1000 residues: {per_res * 1000:.2f} s",
        f"- peak VRAM: {f'{vram} MiB' if vram is not None else 'not logged'}",
        f"- cache size: {size / 1024:.0f} KiB for {len(names)} names "
        f"({size / max(len(names), 1):.0f} B each)",
        f"- full proteome: {len(records)} sequences, {total_res} residues -> projected "
        f"{per_res * total_res / 3600:.1f} h, {size / max(len(names), 1) * len(records) / 2**20:.0f} MiB",
        "",
        "The projection scales by residues; batching is as configured "
        f"(batch_size {run.get('batch_size')}, batch_residues {run.get('batch_residues')}).",
    ]
    text = "\n".join(lines) + "\n"
    Path(args.out).write_text(text)
    print(text)


def _has(regions, word):
    """True when any region carries this word."""
    return any(r == word for r, _, _ in regions)


def _first(regions, word):
    """The first (start, stop) of this word, or None."""
    return next(((s, e) for r, s, e in regions if r == word), None)


def _prf(tp, fp, fn):
    """Precision / recall text for counts."""
    p = tp / (tp + fp) if tp + fp else float("nan")
    r = tp / (tp + fn) if tp + fn else float("nan")
    return f"precision {p:.3f} ({tp}/{tp + fp}), recall {r:.3f} ({tp}/{tp + fn})"


def cmd_compare(args):
    """Write the benchmark report: v1 vs v2, v2 vs UniProt, cuda vs cpu."""
    truth = {}
    with open(args.truth) as f:
        next(f)
        for line in f:
            name, gene, length, tp, sp, tm = line.rstrip("\n").split("\t")
            spans = [[tuple(map(int, x.split("-"))) for x in col.split(",") if x] for col in (tp, sp)]
            truth[name] = {"gene": gene, "tp": spans[0], "sp": spans[1], "tm": int(tm)}
    v2 = {n: read_regions(args.v2, n) for n in truth}
    v2 = {n: r for n, r in v2.items() if r is not None}
    v1 = {n: read_regions(args.v1, n) for n in v2}
    v1 = {n: r for n, r in v1.items() if r is not None}
    out = ["# DeepTMHMM2 benchmark", "",
           f"Sample: {len(truth)} names, {len(v2)} with a v2 prediction, {len(v1)} also with v1.",
           "UniProt worm annotations are mostly \"(predicted)\": agreement, not accuracy.", ""]

    # v1 vs v2 on the shared names
    tm_same = sum(sum(r == "TMhelix" for r, _, _ in v1[n]) == sum(r == "TMhelix" for r, _, _ in v2[n])
                  for n in v1)
    sp_same = sum(_has(v1[n], "signal") == _has(v2[n], "signal") for n in v1)
    out += ["## v1 vs v2", "",
            f"- TM helix count identical: {tm_same}/{len(v1)}",
            f"- signal peptide call identical: {sp_same}/{len(v1)}", ""]
    diffs = [n for n in v1 if _has(v1[n], "signal") != _has(v2[n], "signal")
             or sum(r == "TMhelix" for r, _, _ in v1[n]) != sum(r == "TMhelix" for r, _, _ in v2[n])]
    if diffs:
        out.append("Differing names (first 30): " + ", ".join(diffs[:30]))
        out.append("")

    # v2 against UniProt, transit and signal peptides
    out += ["## v2 vs UniProt", ""]
    for word, key, label in (("transit_peptide", "tp", "transit peptide"),
                             ("signal", "sp", "signal peptide")):
        tp = sum(bool(truth[n][key]) and _has(v2[n], word) for n in v2)
        fp = sum(not truth[n][key] and _has(v2[n], word) for n in v2)
        fn = sum(bool(truth[n][key]) and not _has(v2[n], word) for n in v2)
        out.append(f"- {label}: {_prf(tp, fp, fn)}")
        # length offsets only where UniProt gives a real end (1-1 means unknown)
        offsets = [_first(v2[n], word)[1] - truth[n][key][0][1] for n in v2
                   if truth[n][key] and _has(v2[n], word) and truth[n][key][0][1] > 1]
        if offsets:
            out.append(f"  - end offset v2 - UniProt over {len(offsets)}: median "
                       f"{statistics.median(offsets):+.0f}, within 5 aa "
                       f"{sum(abs(o) <= 5 for o in offsets)}/{len(offsets)}")
    tm_v2 = sum(truth[n]["tm"] == sum(r == "TMhelix" for r, _, _ in v2[n]) for n in v2)
    out += [f"- TM helix count equal to UniProt's: {tm_v2}/{len(v2)}", ""]
    tp_named = [(n, truth[n]["gene"], _first(v2[n], "transit_peptide"), truth[n]["tp"])
                for n in v2 if truth[n]["tp"] or _has(v2[n], "transit_peptide")]
    out += ["### Transit peptide calls", "", "| name | gene | v2 | UniProt |", "|---|---|---|---|"]
    for n, g, call, uni in sorted(tp_named):
        shown = f"{call[0]}-{call[1]}" if call else "-"
        out.append(f"| {n} | {g} | {shown} | {','.join(f'{s}-{e}' for s, e in uni) or '-'} |")
    out.append("")

    # cuda vs cpu: the cached (cuda) result must equal the cpu one exactly
    if args.cpu:
        names = [n for n in read_names(args.cpu_names)] if args.cpu_names else list(v2)
        pairs = [(n, v2.get(n) or read_regions(args.v2, n), read_regions(args.cpu, n))
                 for n in names]
        pairs = [(n, a, b) for n, a, b in pairs if a is not None and b is not None]
        same = [n for n, a, b in pairs if a == b]
        out += ["## cuda vs cpu", "", f"- identical region lists: {len(same)}/{len(pairs)}"]
        for n, a, b in pairs:
            if a != b:
                out.append(f"  - {n}: cuda {a} | cpu {b}")
        out.append("")
    text = "\n".join(out) + "\n"
    Path(args.out).write_text(text)
    print(text)


def main():
    """Parse the subcommand and run it."""
    parser = ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("sample")
    p.add_argument("--fasta", required=True)
    p.add_argument("--db", default=str(_DEFAULT_DB))
    p.add_argument("--n", type=int, default=200, help="random sequences besides the TP set")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--out", required=True, help="names file")
    p.add_argument("--truth", required=True, help="UniProt truth TSV")
    p.add_argument("--cmp-n", type=int, default=20, help="size of the cuda-vs-cpu subset")
    p.add_argument("--cmp-out", required=True, help="names file for the cpu subset")
    p.set_defaults(func=cmd_sample)
    p = sub.add_parser("genes")
    p.add_argument("--fasta", required=True)
    p.add_argument("--db", default=str(_DEFAULT_DB))
    p.add_argument("--genes", nargs="+", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_genes)
    p = sub.add_parser("show")
    p.add_argument("--cache-dir", required=True)
    p.add_argument("--names", required=True)
    p.add_argument("--check", action="store_true", help="fail unless smoke genes match BioLib")
    p.set_defaults(func=cmd_show)
    p = sub.add_parser("estimate")
    p.add_argument("--cache-dir", required=True)
    p.add_argument("--names", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--vram-log", default=None)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_estimate)
    p = sub.add_parser("compare")
    p.add_argument("--truth", required=True)
    p.add_argument("--v1", required=True, help="v1 topology_cache directory")
    p.add_argument("--v2", required=True, help="v2 cache directory (cuda)")
    p.add_argument("--cpu", default=None, help="v2 cache directory predicted on cpu")
    p.add_argument("--cpu-names", default=None)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_compare)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
