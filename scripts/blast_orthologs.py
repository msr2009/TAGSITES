"""
blast_orthologs.py

CLI entry point for ortholog conservation scoring. The actual search +
alignment is delegated to a backend resolved by scripts/providers.py —
scripts/conservation_remote.py (EBI BLAST + dbfetch + FAMSA, EBI Clustal Omega
fallback) by
default, or a local DIAMOND/MAFFT lookup when batch.config.json sets
backends.conservation to a local mode. With no config file present this
always resolves to "remote", so the Shiny app's behavior here is unchanged.

Matt Rich, 9/2024 / updated 2026 — EBI REST calls via ebi_rest.py; backend-split 2026
"""

import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from providers import resolve


def hit_to_dict(j):
    """Convert one JSON BLAST hit to a compact dict.

    bits_per_res is the HSP's bit score divided by its aligned length. Unlike
    the e-value it carries no database-size term (E = K*m*n*2**-S) and no query-
    length term, so one threshold means the same thing for a 60-residue protein
    and a 2000-residue one, and the same thing in Swiss-Prot as in TrEMBL. It is
    0.0 when the search backend reported no bit score.
    """
    hsp = j["hit_hsps"][0]
    bitscore = float(hsp.get("hsp_bit_score") or 0.0)
    align_len = int(hsp.get("hsp_align_len") or 0)
    return {
        "acc":     j["hit_acc"],
        "species": j["hit_os"],
        "evalue":  float(hsp["hsp_expect"]),
        "identity": float(hsp["hsp_identity"]),
        "length":  int(hsp["hsp_hit_to"]) - int(hsp["hsp_hit_from"]),
        "bitscore": bitscore,
        "align_len": align_len,
        "bits_per_res": (bitscore / align_len) if align_len else 0.0,
        "hitseq":  hsp["hsp_hseq"].replace("-", ""),
    }


def group_hits_by_species(raw_hits, query_species, seq_len, evalue, length_percent,
                          exclude_paralogs, n, min_bits_per_res=0.0):
    """Filter raw BLAST hits by evalue/length, then group by species (best hit per species
    when exclude_paralogs=True; all matching hits otherwise). Stops once n species are seen.

    min_bits_per_res, when above 0, additionally requires each HSP to reach that
    many bit-score bits per aligned residue. A bit score carries no database-size
    term and dividing by the aligned length removes the query-length term, so one
    value means the same stringency for a 60-residue protein as for a 2000-residue
    one — unlike an e-value threshold, which a short query cannot reach at any
    identity (its bit score is bounded near 2 bits/residue). Hits from a backend
    that reports no bit score have bits_per_res 0.0 and are left to the e-value.
    """
    blast_hits = {query_species: []}
    for h in raw_hits:
        d_hit = hit_to_dict(h)

        # e-value is filtered independently of length: a search submitted loose and
        # filtered afterwards (the settings sweep, and any backend whose own e-value
        # floor is looser than the task's) needs this cut to apply on its own.
        if d_hit["evalue"] > evalue:
            continue

        # length-independent stringency; only applied when the backend gave a bit score
        if (min_bits_per_res > 0 and d_hit["align_len"]
                and d_hit["bits_per_res"] < min_bits_per_res):
            continue

        if length_percent != 0:
            if (d_hit["length"] / float(seq_len) < length_percent
                    or d_hit["length"] / float(seq_len) > 1 / length_percent):
                continue

        if exclude_paralogs:
            # store all hits from query species; best hit per other species
            if d_hit["species"] == query_species:
                blast_hits[query_species].append(d_hit)
            else:
                if d_hit["species"] not in blast_hits:
                    blast_hits[d_hit["species"]] = [d_hit]
                elif blast_hits[d_hit["species"]][0]["evalue"] > d_hit["evalue"]:
                    blast_hits[d_hit["species"]] = [d_hit]
        else:
            if d_hit["species"] in blast_hits:
                blast_hits[d_hit["species"]].append(d_hit)
            else:
                blast_hits[d_hit["species"]] = [d_hit]

        if len(blast_hits) >= n:
            break

    return blast_hits


def parse_dbfetch_fasta_record(raw_text):
    """Parse one raw dbfetch FASTA response into (header_word, sequence)."""
    name = raw_text.split("\n")[0].split()[0]
    seq  = "".join(ln for ln in raw_text.split("\n") if not ln.startswith(">"))
    return name, seq


def format_seq_label(acc, species):
    """Build a FASTA header/label combining UniProt accession and species,
    e.g. "P12345_H_sapiens" — always keeps the accession so sequences stay
    traceable even when the species string is missing or unusual. Genus is
    abbreviated and anything past the binomial (strain/collection codes,
    which can run to 100+ chars in UniProt's hit_os field) is dropped.
    """
    acc = acc.split()[0]
    parts = (species or "").split()
    if len(parts) >= 2:
        binomial = f"{parts[0][0]}_{parts[1]}"
    else:
        binomial = parts[0] if parts else ""
    species_clean = re.sub(r"[^A-Za-z0-9]+", "_", binomial).strip("_")
    return f"{acc}_{species_clean}" if species_clean else acc


def write_conservation_meta(out_prefix, backend, db, evalue, max_hits, blast_hits,
                            n_rows, min_bits_per_res=0.0):
    """Write {out_prefix}.meta.json recording how deep this conservation search went.

    A conservation track's meaning depends on the ortholog set behind it, and
    nothing used to record that: a proteome-database build searching 20 species
    and an interactive run searching 100 produced tracks with the same name, the
    same colour and no way to tell them apart. n_species/n_rows are properties of
    the data rather than of the request, so they stay meaningful when the search
    returned fewer hits than asked for.
    """
    species = [s for s, hits in blast_hits.items() if hits]
    meta = {
        "tool": "conservation",
        "backend": backend,
        "db": db,
        "evalue": evalue,
        "max_hits": max_hits,
        "min_bits_per_res": min_bits_per_res,
        "n_species": len(species),
        "n_rows": n_rows,
    }
    try:
        with open(f"{out_prefix}.meta.json", "w") as f:
            json.dump(meta, f)
    except OSError:
        pass  # provenance is not worth failing a finished analysis over
    return meta


def ensure_query_in_alignment_set(fasta_str_list, input_match, seq_name, seq):
    """If no hit exactly matched the query, insert the query itself at the front.

    Returns (fasta_str_list, input_match) — the alignment set Clustal Omega receives
    must contain the query sequence so conservation scoring has a reference row.
    """
    if input_match == "":
        fasta_str_list = [">{}\n{}\n".format(seq_name, seq)] + fasta_str_list[1:]
        input_match = seq_name
    return fasta_str_list, input_match


def main(fasta_in, email, workingdir, name, output,
         n, evalue, db, length_percent,
         align_full_seqs, taxid, clients_folder, exclude_paralogs,
         taxid_file=None, min_perfect_len=40, min_bits_per_res=0.0,
         report=None, job_id_cb=None, resume_job_ids=None):
    """Run ortholog conservation scoring via the configured backend (EBI BLAST
    + FAMSA by default: BLAST → filter hits → fetch full seqs →
    FAMSA, clustalo fallback → JSD scoring); same signature/return value as before the
    backend split.

    job_id_cb(index, jid), when given, is called with the EBI job ID for the
    (single) BLAST submission the remote backend makes, tagged as index 0.
    resume_job_ids, when given, is the job ID list persisted from a previous
    attempt; if index 0 holds an ID, reattach to it via ebi_rest.resume_job()
    instead of resubmitting. Returns {"ebi_status": "pending"|"expired", ...}
    if the resumed job hasn't finished, instead of raising.
    taxid_file, when given, supplies additional taxids (one per line) merged
    with the manually-entered taxid string.
    """
    backend_main = resolve("conservation")
    return backend_main(fasta_in, email, workingdir, name, output,
                         n, evalue, db, length_percent,
                         align_full_seqs, taxid, clients_folder, exclude_paralogs,
                         taxid_file=taxid_file, min_perfect_len=min_perfect_len,
                         min_bits_per_res=min_bits_per_res,
                         report=report, job_id_cb=job_id_cb, resume_job_ids=resume_job_ids)


if __name__ == "__main__":

    from argparse import ArgumentParser

    parser = ArgumentParser()

    parser.add_argument("-f", "--fasta", "--input_file", action="store", type=str, dest="FASTA_IN",
        help="name of fasta file containing seq.", required=True)
    parser.add_argument("--email", action="store", type=str, dest="EMAIL",
        help="email address, required by EBI job submission.", required=True)
    parser.add_argument("--dir", "--working_dir", action="store", type=str, dest="WORKINGDIR",
        help="working directory for output", required=True)
    parser.add_argument("--name", "--run_name", action="store", type=str, dest="NAME",
        help="prefix name for output", required=True)
    parser.add_argument("--output", action="store", type=str, dest="OUTPUT",
        help="user-supplied output filename", default=None)

    parser.add_argument("--taxid", action="store", type=str, dest="TAXID",
        help="taxid to use for blast search", default=1)
    parser.add_argument("--taxid_file", action="store", type=str, dest="TAX_FILE",
        help="file containing taxids for BLAST, one per line", default=None)
    parser.add_argument("-e", "--evalue", action="store", type=float, dest="EVALUE",
        help="evalue threshold for keeping hits (1e-10)", default=1e-10)
    parser.add_argument("-n", "--max_hits", action="store", type=int, dest="MAX_HITS",
        help="max number of hits to keep (100)", default=100)
    parser.add_argument("--db", action="store", type=str, dest="DB",
        help="Uniprot database to search (uniprotkb)", default="uniprotkb")
    parser.add_argument("-l", "--length", action="store", type=float, dest="LENGTH",
        help="minimum match length as percent of input (0)", default=0)
    parser.add_argument("--align-blast-sequence", action="store_false", dest="FULLSEQS",
        help="only align BLAST hit sequences, not full UniProt seqs", default=True)
    parser.add_argument("--clients-folder", action="store", type=str, dest="CLIENTS_FOLDER",
        help="(unused; retained for CLI compatibility)", default="./scripts/")
    parser.add_argument("--exclude-paralogs", action="store_true", dest="EXCLUDE_PARALOGS",
        help="return only best match per non-subject species", default=False)
    parser.add_argument("--min_bits_per_res", action="store", type=float, dest="MIN_BITS_PER_RES",
        help="minimum bit score per aligned residue (0 = off); length- and database-independent,"
             " unlike --evalue", default=0.0)
    parser.add_argument("--min_perfect_len", action="store", type=int, dest="MIN_PERFECT_LEN",
        help="min consecutive perfect-match run to count a BLAST hit as an isoform (40)",
        default=40)

    args, unknowns = parser.parse_known_args()

    main(args.FASTA_IN, args.EMAIL, args.WORKINGDIR, args.NAME, args.OUTPUT,
         args.MAX_HITS, args.EVALUE, args.DB, args.LENGTH, args.FULLSEQS,
         args.TAXID, args.CLIENTS_FOLDER, args.EXCLUDE_PARALOGS,
         taxid_file=args.TAX_FILE, min_perfect_len=args.MIN_PERFECT_LEN,
         min_bits_per_res=args.MIN_BITS_PER_RES)
