"""utility functions for loading and visualizing analysis results"""

import os
import textwrap
from pathlib import Path
import pandas as pd
import json
import plotly.graph_objs as go
from plotly.subplots import make_subplots
from Bio import SeqIO
import numpy as np
from numpy import linspace

from config import ANALYSIS_COLORS, DOMAIN_SOURCE_COLORS, ISOFORM_CLASS_COLORS, GLOBAL_KEYS, TOPOLOGY_SOURCES
from config import PLOT_LINE_COLORS, SECONDARY_STRUCTURE_COLORS
from scripts.task_registry import companion_path
from scripts.paired_features import is_paired, split_paired_rows
from scripts.topology_labels import model_from_meta, relabel_legacy
from scripts.task_registry import (fixed_tracks, paint_order, palette_sources, panel_rows,
                                   source_label, source_tool, sources_in_group, track_labels)
from utils.insertions import insertion_rows


# keyword → short label mapping for Phobius region descriptions from EBI InterProScan5.
# DeepTMHMM's own region words (TMhelix/signal/inside/outside/...) are kept verbatim
# and never pass through this table — see ~/.claude/plans/i-m-considering-a-large-humble-sun.md.
_PHOBIUS_KEYWORDS = [
    ("cytoplasm",              "Cytoplasmic"),
    ("extracellular region",   "Extracellular"),
    ("embedded in the membrane", "Transmembrane"),
    ("signal peptide",         "Signal peptide"),
    ("signal sequence",        "Signal peptide"),
]


def _translate_phobius_desc(desc):
    """Map verbose Phobius region description to a short topology label."""
    d = desc.lower()
    for keyword, label in _PHOBIUS_KEYWORDS:
        if keyword in d:
            return label
    return desc


def _merge_topology_intervals(topology_df):
    """Merge overlapping/contiguous topology rows that share the same source+label.

    Handles cases like Phobius signal peptides, which InterProScan5 emits as several
    overlapping sub-region rows (N-terminal, hydrophobic, C-terminal, whole span).
    DeepTMHMM's regions are already disjoint, so this is a no-op for them, but runs
    unconditionally so there's one code path for every topology source. Preserves
    each row's own source rather than assuming Phobius. Returns a new DataFrame with
    the merged rows.
    """
    merged_rows = []
    for (source, desc), group in topology_df.groupby(["source", "description"], sort=False):
        intervals = sorted(zip(group["start"].astype(int), group["stop"].astype(int)))
        cur_start, cur_stop = intervals[0]
        for start, stop in intervals[1:]:
            # contiguous or overlapping: extend current interval
            if start <= cur_stop + 1:
                cur_stop = max(cur_stop, stop)
            else:
                merged_rows.append({"source": source, "start": cur_start,
                                    "stop": cur_stop, "description": desc})
                cur_start, cur_stop = start, stop
        merged_rows.append({"source": source, "start": cur_start,
                            "stop": cur_stop, "description": desc})
    return pd.DataFrame(merged_rows, columns=["source", "start", "stop", "description"])


def _isoform_n(iso_result):
    """Number of isoforms in an isoforms JSON dict."""
    return len(iso_result.get("isoforms", []))


def _isoform_nonconstit_coverage(iso_result):
    """Sum of "skipped" residue span across non-query isoforms.

    Used as a tie-break: more differentiated coverage = more informative task.
    """
    total = 0
    for iso in iso_result.get("isoforms", []):
        if iso.get("is_query"):
            continue
        for start, stop in iso.get("skipped", []):
            total += stop - start + 1
    return total


def _select_isoform_candidate(candidates):
    """Choose the most informative isoforms dict from a list of (task_name, iso_result).

    Ranking: UniProt-sourced over BLAST-inferred → highest isoform count →
    most non-constitutive residue coverage → original task order (stable).
    Returns the winning iso_result dict.
    """
    # sort is stable: last key dominates, so apply in reverse priority order
    ranked = sorted(
        candidates,
        key=lambda item: (item[1].get("source") == "uniprot",
                           _isoform_n(item[1]), _isoform_nonconstit_coverage(item[1])),
        reverse=True,
    )
    task_name, best = ranked[0]
    n = _isoform_n(best)
    if len(candidates) > 1:
        print(f"Isoforms: selected task '{task_name}' (source={best.get('source')}, N={n}) "
              f"from {len(candidates)} candidates.")
    return best


# ── optional in-memory load cache (batch app) ─────────────────────────────────
# Off by default, so the single-protein app always re-reads files. The batch app turns it on
# and fills it in a background thread, making a protein switch in Results a dict lookup.
# Keys include every task output's mtime, so a re-run task is re-read.
_LOAD_CACHE = {"on": False, "max": 0, "data": None, "lock": None}


def enable_load_cache(max_entries=500):
    """Turn on the results load cache (LRU of max_entries runs x loader)."""
    import threading
    from collections import OrderedDict
    _LOAD_CACHE.update(on=True, max=max_entries, data=OrderedDict(), lock=threading.Lock())


def _load_cache_key(kind, json_in):
    """Cache key: loader kind, run identity, task definitions and output-file mtimes."""
    gb = json_in.get("global", {})
    tasks = json_in.get("tasks", {})
    mtimes = []
    # mtimes of the files the loaders read, so a re-run task invalidates its entry
    for t in sorted(tasks):
        out = (tasks[t].get("args") or {}).get("output", "")
        mtimes.append((out, os.path.getmtime(out) if out and os.path.exists(out) else None))
    return (kind, gb.get("working_dir", ""), gb.get("run_name", ""), gb.get("pdb", ""),
            json.dumps(tasks, sort_keys=True, default=str), tuple(mtimes))


def cached_load(kind, json_in, fn, *args):
    """fn(json_in, *args), memoized when the load cache is on."""
    if not _LOAD_CACHE["on"]:
        return fn(json_in, *args)
    key = _load_cache_key(kind, json_in)
    with _LOAD_CACHE["lock"]:
        data = _LOAD_CACHE["data"]
        if key in data:
            data.move_to_end(key)
            return data[key]
    value = fn(json_in, *args)
    with _LOAD_CACHE["lock"]:
        data[key] = value
        # evict least recently used runs past the cap
        while len(data) > _LOAD_CACHE["max"]:
            data.popitem(last=False)
    return value


def _split_legacy_pairs(dat, run_json):
    """Split unsplit two-residue bond rows of a range frame; other rows are untouched."""
    paired = [is_paired(*r) for r in dat[["source", "start", "stop", "description"]].itertuples(
        index=False)]
    # the common case (new runs, proteins without bonds) skips the FASTA read entirely
    if not any(paired):
        return dat
    sequence = load_run_metadata(run_json)["query_seq"] if run_json else None
    cols = list(dat.columns)
    rows = split_paired_rows([tuple(r) for r in dat[cols].itertuples(index=False)], sequence)
    return pd.DataFrame(rows, columns=cols)


def load_data_from_json(json_in, type_dict):
    """Load per-task result TSVs referenced in the run JSON.

    Returns (aa_df, range_df, aln_meta_list, iso_result).
    aln_meta_list: list of (aln_path, task_name, params_dict) for blast tasks.
    iso_result: the isoforms JSON dict (see derive_isoforms.py) chosen from all blast
    tasks, or None if no task produced isoform data.
    Tasks whose output files don't exist yet are skipped with a warning.
    """
    df = pd.DataFrame(columns=["pos"])
    range_cols = ["source", "start", "stop", "description"]
    dat = pd.DataFrame(columns=range_cols)
    alns = []  # list of (aln_path, task_name, params_dict)
    iso_candidates = []  # list of (task_name, iso_result) from all blast tasks

    # accept dict, JSON string, or file path
    j = {}
    if isinstance(json_in, dict):
        j = json_in
    elif isinstance(json_in, str):
        try:
            j = json.loads(json_in)
        except ValueError:
            try:
                with open(json_in, "r") as f:
                    j = json.load(f)
            except (ValueError, FileNotFoundError):
                raise IOError(f"Cannot read JSON from: {json_in}")

    for task, v in j.get("tasks", {}).items():
        analysis    = v.get("type", "")
        output_path = v.get("args", {}).get("output", "")

        # reagents tasks feed the Reagents tab, not the Results plots; their phastCons
        # sidecar (phastcons_track.py, one row per residue) is the one exception
        if analysis == "reagents":
            phast_path = str(Path(output_path).with_suffix("")) + ".phastcons.tsv" \
                if output_path else ""
            if phast_path and os.path.exists(phast_path):
                try:
                    read_df = pd.read_csv(phast_path, sep="\t", header=None, comment="#",
                                          na_values=[-1000])
                    tmp_df = pd.DataFrame({"pos": range(1, read_df.shape[0] + 1),
                                           "PHASTCONS_phastcons": read_df.iloc[:, 1]})
                    df = pd.merge(df, tmp_df, how="outer", on="pos")
                except Exception as e:
                    print(f"Error loading phastCons track {phast_path}: {e}")
            continue

        # skip tasks whose output files haven't been written yet
        if not output_path or not os.path.exists(output_path):
            print(f"Output not found for task '{task}' ({analysis}): {output_path}")
            continue

        if analysis in type_dict["CONTINUOUS"]:
            try:
                read_df = pd.read_csv(output_path, sep="\t",
                                      header=None, comment="#", na_values=[-1000])
                tmp_df = pd.DataFrame()
                # positions are 1-based, one row per residue in the output file
                tmp_df["pos"] = [x + 1 for x in range(read_df.shape[0])]
                divisor = 100.0 if analysis == "plddt" else 1.0
                tmp_df[task] = read_df.iloc[:, 1].div(divisor)
                df = pd.merge(df, tmp_df, how="outer", on="pos")
                # pLDDT tasks also produce a companion SASA file
                if analysis == "plddt":
                    sasa_path = companion_path(output_path, "plddt", "sasa")
                    if os.path.exists(sasa_path):
                        try:
                            sasa_df = pd.read_csv(sasa_path, sep="\t", header=None,
                                                  comment="#", na_values=[-1000])
                            stmp = pd.DataFrame()
                            stmp["pos"] = sasa_df.iloc[:, 0].astype(int)
                            sasa_vals = sasa_df.iloc[:, 1].rolling(window=3, center=True, min_periods=1).mean().clip(upper=1.0)
                            stmp[task + "_sasa"] = sasa_vals
                            df = pd.merge(df, stmp, how="outer", on="pos")
                        except Exception as e:
                            print(f"Error loading SASA for task '{task}': {e}")
                    else:
                        print(f"SASA file not found for task '{task}': {sasa_path}")
                    # pLDDT tasks also produce companion hydrophobic-patch files
                    hydro_path = companion_path(output_path, "plddt", "hydrophobic")
                    if os.path.exists(hydro_path):
                        try:
                            hydro_df = pd.read_csv(hydro_path, sep="\t", header=None,
                                                   comment="#", na_values=[-1000])
                            htmp = pd.DataFrame()
                            htmp["pos"] = hydro_df.iloc[:, 0].astype(int)
                            hydro_vals = hydro_df.iloc[:, 1].rolling(window=3, center=True, min_periods=1).mean()
                            htmp[task + "_hydro"] = hydro_vals
                            df = pd.merge(df, htmp, how="outer", on="pos")
                        except Exception as e:
                            print(f"Error loading hydrophobic patch score for task '{task}': {e}")
                    else:
                        print(f"Hydrophobic patch file not found for task '{task}': {hydro_path}")
                    patches_path = companion_path(output_path, "plddt", "patches")
                    if os.path.exists(patches_path) and os.path.getsize(patches_path) > 0:
                        try:
                            patches_df = pd.read_csv(patches_path, sep="\t", names=range_cols)
                            dat = pd.concat([dat, patches_df], ignore_index=True)
                        except Exception as e:
                            print(f"Error loading hydrophobic patches for task '{task}': {e}")
                    # helix / strand runs (scripts/dssp_numpy.py); absent for runs made before it
                    ss_path = companion_path(output_path, "plddt", "ss")
                    if os.path.exists(ss_path) and os.path.getsize(ss_path) > 0:
                        try:
                            ss_df = pd.read_csv(ss_path, sep="\t", names=range_cols)
                            dat = pd.concat([dat, ss_df], ignore_index=True)
                        except Exception as e:
                            print(f"Error loading secondary structure for task '{task}': {e}")
                # blast tasks also produce companion files
                if analysis == "blast":
                    aln_path = companion_path(output_path, "blast", "alignment")
                    # collect user-visible params for the alignment pane
                    _skip = GLOBAL_KEYS | {"output", "fasta"}
                    params = {k: val for k, val in v.get("args", {}).items()
                              if k not in _skip and val not in ("", None)}
                    alns.append((aln_path, task, params))
                    # query insertions (conservation -1000 gaps) as range rows, with the
                    # ortholog depth that scoring uses to credit them
                    if aln_path and os.path.exists(aln_path):
                        missing = set(tmp_df.loc[tmp_df[task].isna(), "pos"])
                        ins = insertion_rows(output_path, aln_path, missing)
                        if ins:
                            dat = pd.concat([dat, pd.DataFrame(ins, columns=range_cols)],
                                            ignore_index=True)
                    # collect isoform records from all blast tasks; best candidate
                    # is selected after the loop to avoid first-task-wins ordering bias
                    iso_path = companion_path(output_path, "blast", "isoforms")
                    if os.path.exists(iso_path) and os.path.getsize(iso_path) > 0:
                        try:
                            with open(iso_path) as f:
                                iso_result = json.load(f)
                            if iso_result.get("isoforms"):
                                iso_candidates.append((task, iso_result))
                        except Exception as e:
                            print(f"Error loading isoform data for task '{task}': {e}")
            except Exception as e:
                print(f"Error loading continuous data for task '{task}': {e}")
                continue

        elif analysis in type_dict["RANGE"]:
            try:
                tmp_dat = pd.read_csv(output_path, sep="\t", names=range_cols)
                if analysis == "topology":
                    tmp_dat = _relabel_topology(tmp_dat, output_path)
                dat = pd.concat([dat, tmp_dat], ignore_index=True)
            except Exception as e:
                print(f"Error loading range data for task '{task}': {e}")
                continue

        else:
            print(f"Unknown analysis type '{analysis}' for task '{task}'. Skipping.")
            continue

    # pick the most informative isoform candidate; kept separate from range_df —
    # isoforms get their own pane, not a row in the annotations feature panel
    iso_result = _select_isoform_candidate(iso_candidates) if iso_candidates else None

    # runs and database exports made before scripts/paired_features.py still carry a
    # disulfide / cross-link as one start..end span; split it into its two bonded residues
    if not dat.empty:
        dat = _split_legacy_pairs(dat, j)

    # translate verbose Phobius descriptions (DeepTMHMM's own region words pass through
    # untouched) and merge overlapping intervals per (source, label)
    if not dat.empty:
        mask = dat["source"].isin(TOPOLOGY_SOURCES)
        phobius_mask = dat["source"] == "Phobius"
        dat.loc[phobius_mask, "description"] = dat.loc[phobius_mask, "description"].map(_translate_phobius_desc)
        topology_merged = _merge_topology_intervals(dat[mask])
        dat = pd.concat([dat[~mask], topology_merged], ignore_index=True)

    # screen deletion alleles say nothing about where to tag (see MAX_MUTAGENESIS_SPAN)
    dat = drop_large_mutagenesis(dat)

    return df, dat, alns, iso_result


def _relabel_topology(rows, output_path):
    """Give pre-split "DeepTMHMM" rows their exact tool label from the task's .meta.json."""
    meta_path = f"{output_path}.meta.json"
    if rows.empty or not os.path.exists(meta_path):
        return rows
    try:
        with open(meta_path) as f:
            model = model_from_meta(json.load(f))
    except (OSError, ValueError):
        return rows
    rows["source"] = rows["source"].map(lambda s: relabel_legacy(s, model))
    return rows


def load_isoforms_from_json(json_in):
    """Load just the winning isoforms dict for a run, without loading any task TSVs.

    Cheaper than load_data_from_json for callers (e.g. the Reagents tab) that only need
    isoform records for annotation, not the full continuous/range track data. Same
    companion-file discovery and candidate selection as load_data_from_json above.
    """
    j = {}
    if isinstance(json_in, dict):
        j = json_in
    elif isinstance(json_in, str):
        try:
            j = json.loads(json_in)
        except ValueError:
            try:
                with open(json_in, "r") as f:
                    j = json.load(f)
            except (ValueError, FileNotFoundError):
                raise IOError(f"Cannot read JSON from: {json_in}")

    iso_candidates = []
    for task, v in j.get("tasks", {}).items():
        if v.get("type", "") != "blast":
            continue
        output_path = v.get("args", {}).get("output", "")
        if not output_path:
            continue
        iso_path = companion_path(output_path, "blast", "isoforms")
        if os.path.exists(iso_path) and os.path.getsize(iso_path) > 0:
            try:
                with open(iso_path) as f:
                    iso_result = json.load(f)
                if iso_result.get("isoforms"):
                    iso_candidates.append((task, iso_result))
            except Exception as e:
                print(f"Error loading isoform data for task '{task}': {e}")

    return _select_isoform_candidate(iso_candidates) if iso_candidates else None


def run_display_title(json_content):
    """Heading for the Results tab: the gene name when one is known, else the run name.

    A precomputed run's name is the database protein id (an accession), which keys every
    output file and so cannot be renamed, but proteome_export records the gene name beside
    it. Rendered as "gly-8 (O45293)" so the accession stays visible.
    """
    g = (json_content or {}).get("global", {}) if isinstance(json_content, dict) else {}
    run_name = g.get("run_name", "") or ""
    gene = (g.get("proteome_db") or {}).get("gene_name") or ""
    if not gene or gene == run_name:
        return run_name
    return "{} ({})".format(gene, run_name)


def load_run_metadata(json_in):
    """Extract run-level metadata needed by the results UI (sequence, PDB path, task params).

    Returns a dict with keys:
      query_seq  — the full protein sequence as a string (or "" on error)
      pdb_path   — absolute path to a PDB file if one exists, else ""
      seq_len    — integer sequence length
    """
    j = {}
    if isinstance(json_in, dict):
        j = json_in
    elif isinstance(json_in, str):
        try:
            j = json.loads(json_in)
        except ValueError:
            try:
                with open(json_in, "r") as f:
                    j = json.load(f)
            except (ValueError, FileNotFoundError):
                return {"query_seq": "", "pdb_path": "", "seq_len": 0}

    g = j.get("global", {})
    query_seq = ""
    fasta_path = g.get("input_file", "")
    if fasta_path and os.path.exists(fasta_path):
        try:
            with open(fasta_path) as fh:
                for rec in SeqIO.parse(fh, "fasta"):
                    query_seq = str(rec.seq)
                    break
        except Exception:
            pass

    # PDB: first check explicit global pdb field, then look for AFDB-downloaded file
    pdb_path = g.get("pdb", "")
    if not pdb_path or not os.path.exists(pdb_path):
        working_dir = g.get("working_dir", "")
        run_name = g.get("run_name", "")
        af_pdb = os.path.join(working_dir, f"{run_name}.AF.pdb")
        pdb_path = af_pdb if os.path.exists(af_pdb) else ""

    return {
        "query_seq": query_seq,
        "pdb_path": pdb_path,
        "seq_len": len(query_seq),
        "track_names": track_display_names(j),
        "source_versions": source_versions(j),
    }


def _sidecar_tool_version(meta):
    """(source key, version) a task's .meta.json records, or (None, None).

    New sidecars carry "tool" and "version"; topology sidecars written before that are read
    from their BioLib app pin ("DTU/DeepTMHMM2:0.0.18") or local model sha.
    """
    tool, version = meta.get("tool"), meta.get("version")
    if tool:
        return tool, str(version) if version else None
    if model_from_meta(meta) == "v2":
        app = str(meta.get("app", ""))
        if ":" in app:
            return "DeepTMHMM2", app.rsplit(":", 1)[1]
        sha = str(meta.get("sha") or "")
        return "DeepTMHMM2", f"local {sha[:7]}" if sha else None
    return None, None


def source_versions(j):
    """Map each range-row source to the tool version its task's .meta.json recorded."""
    versions = {}
    for task, v in j.get("tasks", {}).items():
        output_path = v.get("args", {}).get("output", "")
        meta_path = f"{output_path}.meta.json"
        if not output_path or not os.path.exists(meta_path):
            continue
        try:
            with open(meta_path) as f:
                tool, version = _sidecar_tool_version(json.load(f))
        except (OSError, ValueError):
            continue
        if tool and version:
            versions[tool] = version
    return versions


def source_tool_info(source, versions=None):
    """Row-label tooltip for a source: its tool name, and the version the run recorded."""
    info = {"label": source_tool(source)}
    if (versions or {}).get(source):
        info["version"] = versions[source]
    return info


def _sidecar_depth(output_path):
    """Species count a task's .meta.json recorded, or None.

    Only the conservation task writes n_species. It is worth showing because the same
    track can be built at very different depths — a database-exported run carries the
    batch's max_hits (20 species), a live run the app's (100) — and nothing else on the
    plot distinguishes them.
    """
    meta_path = f"{output_path}.meta.json"
    if not output_path or not os.path.exists(meta_path):
        return None
    try:
        with open(meta_path) as f:
            n = json.load(f).get("n_species")
        return int(n) if n else None
    except (OSError, ValueError, TypeError):
        return None


def track_display_names(j):
    """Map each continuous-track column of a run JSON to one label shared by plot, Color-by and legend."""
    names = {}
    for task, v in j.get("tasks", {}).items():
        analysis = v.get("type", "")
        args = v.get("args", {})
        job = _job_label(task, analysis)
        # Swiss-Prot searches are named for the database, scoped searches for their clade
        if "swissprot" in str(args.get("db", "")).lower():
            scope = "Swiss-Prot"
        else:
            scope = v.get("scope_name") or job
        # how deep the search went, for a task that records it (conservation only)
        depth = _sidecar_depth(args.get("output", ""))
        # label templates live in task_definitions.json (track_labels, fixed_tracks)
        for suffix, template in track_labels(analysis).items():
            label = template.format(scope=scope, job=job)
            names[task + suffix] = f"{label} (n={depth})" if depth else label
        names.update(fixed_tracks(analysis))
    # two tracks that resolve to one label (e.g. two pLDDT jobs) keep their job name apart
    counts = {}
    for label in names.values():
        counts[label] = counts.get(label, 0) + 1
    for col, label in list(names.items()):
        if counts[label] > 1:
            names[col] = f"{label} [{_job_label(col, _guess_analysis_type(col))}]"
    return names


def _job_label(col, analysis):
    """Strip the trailing '_<analysis>' suffix from a task column name, e.g. 'BROAD_blast' -> 'BROAD'."""
    suffix = "_" + analysis
    return col[:-len(suffix)] if col.lower().endswith(suffix) else col


def load_reagents_df(json_in):
    """Load the precomputed Reagents TSV referenced by a run JSON, for scoring purposes.

    Mirrors how modules/reagents_server.py locates the file. Returns a DataFrame
    with columns [residue_index, distance, dist_to_5p_splice, dist_to_3p_splice]
    (one row per residue × guide), or None if the Reagents task hasn't been run
    or its output isn't on disk yet.
    """
    j = {}
    if isinstance(json_in, dict):
        j = json_in
    elif isinstance(json_in, str):
        try:
            j = json.loads(json_in)
        except ValueError:
            try:
                with open(json_in, "r") as f:
                    j = json.load(f)
            except (ValueError, FileNotFoundError):
                return None

    reagent_args = j.get("tasks", {}).get("REAGENTS_reagents", {}).get("args", {})
    tsv_path = reagent_args.get("output", "")
    if not tsv_path or not os.path.exists(tsv_path):
        return None

    try:
        df = pd.read_csv(tsv_path, sep="\t")
        cols = ["residue_index", "distance", "dist_to_5p_splice", "dist_to_3p_splice"]
        return df[[c for c in cols if c in df.columns]]
    except Exception as e:
        print(f"Error loading reagents TSV for scoring: {e}")
        return None


###FOR PLOTTING RESULTS DATA

def assign_task_colors(aa_df):
    """Assign each track column its own color from PLOT_LINE_COLORS, in column order.

    One palette across all analysis types, so tracks never share a color until there are
    more tracks than colors (then the cycle repeats). Column order follows the run JSON's
    task order, so colors are stable for a run.
    """
    return {col: PLOT_LINE_COLORS[i % len(PLOT_LINE_COLORS)]
            for i, col in enumerate(aa_df.columns[1:])}


def _guess_analysis_type(task_name):
    """Return the analysis type keyword (blast/plddt/scores/…) matching a task name."""
    t = task_name.lower()
    # sasa is co-produced by the pLDDT task; group it there for color palette purposes
    if t.endswith("_sasa"):
        return "plddt"
    if t.endswith("_hydro"):
        return "hydrophobic"
    for analysis in ANALYSIS_COLORS:
        if analysis in t:
            return analysis
    return "unknown"


def _wrap_hover(text, width=40):
    """Wrap hover text with <br> so long tooltips stay inside the plot area."""
    return "<br>".join(textwrap.wrap(str(text), width=width, break_long_words=True)) or str(text)


def plot_results(aa_df, range_df, title="Results Plot"):
    """Build the two-row Plotly results figure (continuous scores + range annotations).

    Colors are stable: driven by ANALYSIS_COLORS and DOMAIN_SOURCE_COLORS from config.
    The row-3 sequence heatmap has been removed; the sequence strip is a separate
    interactive JS component.
    """
    fig = make_subplots(
        rows=2, cols=1,
        shared_xaxes=True,
        row_heights=[0.65, 0.35],
    )

    task_colors = assign_task_colors(aa_df)

    # row 1: continuous per-position scores — one line per task column
    for col_name in aa_df.columns[1:]:
        color = task_colors.get(col_name, "#888888")
        # property-score and hydrophobicity lines clutter the default view; start hidden
        # (SASA stays on), user can still click them on in the legend
        off_by_default = col_name.endswith("_scores") or col_name.endswith("_hydro")
        fig.add_trace(
            go.Scatter(
                x=aa_df["pos"], y=aa_df[col_name],
                mode="lines", name=col_name,
                line=dict(color=color),
                visible="legendonly" if off_by_default else True,
            ),
            row=1, col=1
        )
    fig.update_yaxes(
        title_text="Score", row=1, col=1, fixedrange=True,
        rangemode="tozero",
        tickmode="array", tickvals=[0, 0.25, 0.5, 0.75, 1.0],
    )

    # row 2: range/categorical data — filled rectangles per annotation, one
    # color per unique (source, description) so e.g. "Signal peptide" and
    # "Transmembrane" (both Phobius) are visually distinguishable, not just
    # all-Phobius-is-purple.
    height = 2
    rows = _present_rows(range_df)
    y_positions = {s: 2 * (i + 1) for i, (_, sources, _) in enumerate(rows) for s in sources}
    color_map = _annotation_color_map(range_df)

    # opacity for hydrophobic patches scales with total patch hydrophobicity
    # (min-max normalized across patches present in this run)
    patch_alpha = {}
    patch_rows = range_df[range_df["source"] == "hydrophobic_patch"]
    if not patch_rows.empty:
        totals = {desc: _parse_patch_description(desc)[1] for desc in patch_rows["description"].unique()}
        lo, hi = min(totals.values()), max(totals.values())
        span = hi - lo
        for desc, total in totals.items():
            frac = (total - lo) / span if span > 0 else 1.0
            patch_alpha[desc] = 0.25 + 0.65 * frac  # keep even the weakest patch visible

    legend_seen = set()
    for _, row in range_df.iterrows():
        source = row["source"]
        if source not in y_positions:
            continue
        start, stop, desc = row["start"], row["stop"], row["description"]
        y0 = y_positions[source] - height * 0.3
        y1 = y_positions[source] + height * 0.3
        key = (str(source), str(desc))
        color = color_map.get(key, DOMAIN_SOURCE_COLORS.get(source, "#888888"))
        if source == "hydrophobic_patch":
            label, total_hydro = _parse_patch_description(desc)
            display_name = f"Hydrophobic {label} (Σ={total_hydro:.2f})"
            color = _hex_to_rgba(color, patch_alpha.get(str(desc), 1.0))
        elif source == "secondary_structure":
            display_name = str(desc)
            color = SECONDARY_STRUCTURE_COLORS.get(str(desc), color)
        else:
            display_name = f"{desc} ({source_label(source)})"
        first_of_label = key not in legend_seen
        legend_seen.add(key)
        fig.add_trace(
            go.Scatter(
                x=[start, stop, stop, start, start],
                y=[y0, y0, y1, y1, y0],
                mode="lines", fill="toself",
                fillcolor=color, line=dict(color=color),
                name=display_name,
                legendgroup=f"{source}|{desc}",
                showlegend=first_of_label,
                hovertemplate=_wrap_hover(f"{display_name} ({start}-{stop})") + "<extra></extra>",
            ),
            row=2, col=1
        )
    fig.update_layout(yaxis2=dict(
        tickmode="array",
        tickvals=[2 * (i + 1) for i in range(len(rows))],
        ticktext=[label for _, _, label in rows],
        fixedrange=True,
    ))
    fig.update_xaxes(title_text="Position (aa)", row=2, col=1)

    fig.update_layout(
        title=title,
        showlegend=True,
        xaxis=dict(fixedrange=False),
        hovermode="closest",
        hoverlabel=dict(align="left", namelength=-1),
        height=500,
        margin=dict(l=60, r=20, t=40, b=40),
    )
    return go.Figure(fig)


def _hex_to_rgba(hex_color, alpha):
    """Convert '#rrggbb' to an 'rgba(r,g,b,a)' string for Plotly fill opacity."""
    r, g, b = _hex_to_rgb(hex_color)
    return f"rgba({r},{g},{b},{alpha:.2f})"


def _task_color(task_name):
    """Return the first palette color for a task's analysis type (used as gradient endpoint)."""
    analysis = _guess_analysis_type(task_name)
    palette = ANALYSIS_COLORS.get(analysis, ["#888888"])
    return palette[0]


# ── Named colormaps (t, (r, g, b)) stops, t ∈ [0, 1] ───────────────────────

_VIRIDIS = [
    (0.000, (68,  1,  84)),  (0.111, (72,  40, 120)),  (0.222, (62,  74, 137)),
    (0.333, (49, 104, 142)), (0.444, (38, 130, 142)),  (0.556, (31, 158, 137)),
    (0.667, (53, 183, 121)), (0.778, (110, 206,  88)), (0.889, (181, 222,  43)),
    (1.000, (253, 231,  37)),
]

_PLASMA = [
    (0.00, (13,  8,  135)), (0.25, (126,  3, 168)),
    (0.50, (203, 70, 121)), (0.75, (248, 149,  64)),
    (1.00, (240, 249,  33)),
]

# matplotlib "cool": cyan → magenta
_COOL = [
    (0.0, (0, 255, 255)),
    (1.0, (255, 0, 255)),
]

# blue-white-red diverging: polar (buried/hydrophilic) → hydrophobic surface exposure
_BWR = [
    (0.0, (33,  102, 172)),
    (0.5, (247, 247, 247)),
    (1.0, (178, 24,  43)),
]

# white → black, as the UCSC browser draws phastCons (black = most conserved)
_GRAYS = [
    (0.0, (255, 255, 255)),
    (1.0, (0,   0,   0)),
]

# pLDDT gradient: band boundary values are used as t stops so the colour
# transitions coincide with the categorical 4-band cutoffs (stored 0–1)
_PLDDT_GRADIENT = [
    (0.00, (255, 125, 69)),   # very low  → orange  (#FF7D45)
    (0.50, (255, 219, 19)),   # low       → yellow  (#FFDB13)
    (0.70, (101, 203, 243)),  # confident → cyan    (#65CBF3)
    (1.00, (0,   83, 214)),   # very high → blue    (#0053D6)
]


# conservation values at or above this saturate the top of the structure colormap
BLAST_CMAP_MAX = 0.7


def _interp_cmap(t, stops):
    """Interpolate a (t, (r,g,b)) stop list at value t ∈ [0, 1]."""
    t = max(0.0, min(1.0, t))
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i + 1]
        if t <= t1:
            f = (t - t0) / (t1 - t0) if t1 > t0 else 0.0
            r = int(c0[0] + f * (c1[0] - c0[0]))
            g = int(c0[1] + f * (c1[1] - c0[1]))
            b = int(c0[2] + f * (c1[2] - c0[2]))
            return f"#{r:02x}{g:02x}{b:02x}"
    c = stops[-1][1]
    return f"#{c[0]:02x}{c[1]:02x}{c[2]:02x}"


def _pick_gradient_cmap(task_name):
    """Return the stop list for a gradient based on track type."""
    if task_name.endswith("_sasa"):
        return _COOL
    if task_name.endswith("_hydro"):
        return _BWR
    analysis = _guess_analysis_type(task_name)
    if analysis == "plddt":
        return _PLDDT_GRADIENT
    if analysis == "blast":
        return _VIRIDIS
    if analysis == "phastcons":
        return _GRAYS
    return _PLASMA


def residue_colors_for_track(aa_df, task_name, hex_color=None):
    """Compute per-residue hex colors for a continuous track.

    pLDDT tracks use the AlphaFold 4-band categorical scheme; all other tracks
    use the gradient appropriate for their type (see _pick_gradient_cmap).
    Use residue_colors_gradient() directly to force gradient mode on pLDDT.
    """
    if task_name not in aa_df.columns:
        return []
    if _guess_analysis_type(task_name) == "plddt" and not task_name.endswith("_sasa"):
        return _residue_colors_plddt(aa_df, task_name)
    return residue_colors_gradient(aa_df, task_name)


def residue_colors_gradient(aa_df, task_name, hex_color=None):
    """Per-residue gradient colors routed by track type (hex_color ignored, kept for API compat)."""
    if task_name not in aa_df.columns:
        return []
    stops = _pick_gradient_cmap(task_name)
    # conservation is pinned to [0, BLAST_CMAP_MAX]; other tracks use [0, 1]
    vmax = BLAST_CMAP_MAX if stops is _VIRIDIS else 1.0
    series = aa_df.set_index("pos")[task_name]
    colors = []
    for pos in sorted(series.index):
        v = series.get(pos, float("nan"))
        colors.append("#aaaaaa" if pd.isna(v) else _interp_cmap(v / vmax, stops))
    return colors


def _residue_colors_plddt(aa_df, task_name):
    """Apply the standard AlphaFold pLDDT 4-band color scheme.

    Values are stored 0–1 (divided by 100 at load time):
      ≥ 0.90  very high confidence → dark blue  #0053D6
      ≥ 0.70  confident            → light blue #65CBF3
      ≥ 0.50  low confidence       → yellow     #FFDB13
      <  0.50 very low             → orange     #FF7D45
    """
    series = aa_df.set_index("pos")[task_name]
    colors = []
    for pos in sorted(series.index):
        v = series.get(pos, float("nan"))
        if pd.isna(v):
            colors.append("#ffffff")
        elif v >= 0.90:
            colors.append("#0053D6")
        elif v >= 0.70:
            colors.append("#65CBF3")
        elif v >= 0.50:
            colors.append("#FFDB13")
        else:
            colors.append("#FF7D45")
    return colors


# Qualitative palette for unique-per-annotation coloring — saturated, maximally distinct
_ANNOTATION_PALETTE = [
    "#e41a1c", "#1565c0", "#2e7d32", "#e65100", "#6a1b9a",
    "#00838f", "#ad1457", "#9e9d24", "#283593", "#00695c",
    "#b71c1c", "#0277bd", "#33691e", "#bf360c", "#4a148c",
    "#006064", "#880e4f", "#f9a825", "#1a237e", "#004d40",
]

# Sources whose annotations each get a unique palette colour (task_definitions.json sources)
_FEATURE_SOURCES = palette_sources()

# Structure colorschemes built from annotations: __domains__ shows Pfam domains,
# __sites__ shows UniProt-fetched features (minus mutagenesis) plus regex-predicted modification
# sites, __mutations__ shows the UniProt mutagenesis positions
# (topology sources have their own __topology__ scheme — see TOPOLOGY_SOURCES)
DOMAIN_STRUCT_SOURCES = set(sources_in_group("domains"))
SITES_STRUCT_SOURCES = set(sources_in_group("sites"))
MUTATION_SOURCES = set(sources_in_group("mutations"))
# disorder is shown as its own track; it is deliberately NOT in SITES_STRUCT_SOURCES, so the
# __sites__ colorscheme and the optional "UniProt site" mask both leave disordered stretches alone
DISORDER_SOURCES = set(sources_in_group("disorder"))
# UniProt mutagenesis rows are UniProt_site rows whose description starts with this label
# (tables/uniprot_features.txt); the __mutations__ scheme shows them, __sites__ excludes them
MUTATION_PREFIX = "Mutagenesis:"
# A mutagenesis span longer than this is a deletion allele from a genetic screen, not a
# positional annotation — ubr-1's hp821 covers 2,025 of 2,058 residues, so it says nothing
# about where to tag and, with the batch app's UniProt-site mask on, blanks the protein.
# Point mutations and short spans are kept: those mark functionally required sites.
# scripts/uniprot_features.MAX_DELETION drops the same thing at fetch time, but only where
# UniProt records no replacement residues, and not for data already on disk.
MAX_MUTAGENESIS_SPAN = 20


def drop_large_mutagenesis(range_df, max_span=MAX_MUTAGENESIS_SPAN):
    """Drop UniProt mutagenesis rows spanning more than max_span residues."""
    if range_df is None or range_df.empty:
        return range_df
    is_mut = (range_df["source"].astype(str).eq("UniProt_site")
              & range_df["description"].astype(str).str.startswith(MUTATION_PREFIX))
    too_long = (range_df["stop"] - range_df["start"] + 1) > max_span
    return range_df[~(is_mut & too_long)].reset_index(drop=True)

# paint priority: last painted wins (task_definitions.json sources' "paint")
_FEATURE_PAINT_ORDER = paint_order()


def _present_rows(range_df):
    """Feature-panel rows with data, bottom-up: [(row_id, sources, label), ...].

    A row's label names the sources present in it (DeepTMHMM and DeepTMHMM2 share a row).
    """
    present = set(range_df["source"]) if range_df is not None and not range_df.empty else set()
    rows = []
    for row_id, sources in panel_rows():
        here = [s for s in sources if s in present]
        if here:
            rows.append((row_id, sources, " / ".join(source_label(s) for s in here)))
    return rows


def _annotation_color_map(range_df):
    """Assign unique palette colors to each visible (source, description) pair.

    Only considers rows whose source is in _FEATURE_SOURCES so non-displayed
    InterPro annotations don't consume palette slots.
    Returns an ordered dict {(source, desc): hex_color}.
    """
    color_map = {}
    if range_df is None:
        return color_map
    for _, row in range_df.iterrows():
        if row["source"] not in _FEATURE_SOURCES:
            continue
        key = (str(row["source"]), str(row["description"]))
        if key not in color_map:
            color_map[key] = _ANNOTATION_PALETTE[len(color_map) % len(_ANNOTATION_PALETTE)]
    return color_map


def _select_rows(range_df, sources, mutations):
    """Rows of the given sources; mutations None = all, True = only mutagenesis, False = none."""
    rows = range_df[range_df["source"].isin(sources)]
    if mutations is None:
        return rows
    is_mut = rows["description"].astype(str).str.startswith(MUTATION_PREFIX)
    return rows[is_mut] if mutations else rows[~is_mut]


def residue_colors_for_annotations(range_df, seq_len, sources, mutations=None):
    """Unique color per annotation from the given sources (domains / sites / mutations scheme).

    mutations: None keeps every row, True only UniProt mutagenesis rows, False drops them.
    Colors come from the shared palette over all features, so they match the 2D panel.
    Topology sources (Phobius/DeepTMHMM) are intentionally excluded here — they have
    their own __topology__ colorscheme. Returns (per_residue_colors, legend_items).
    """
    color_map = _annotation_color_map(range_df)
    colors = ["#e8e8e8"] * seq_len
    rows = _select_rows(range_df, sources, mutations)

    # paint in source priority order; later sources land on top
    for source in _FEATURE_PAINT_ORDER:
        for _, row in rows[rows["source"] == source].iterrows():
            key = (str(row["source"]), str(row["description"]))
            color = color_map.get(key)
            if color is None:
                continue
            start, stop = int(row["start"]), int(row["stop"])
            stop = min(stop, seq_len)
            colors[start - 1:stop] = [color] * (stop - (start - 1))

    shown = set(zip(rows["source"].astype(str), rows["description"].astype(str)))
    legend_items = [
        {"color": color, "label": f"{desc} ({source_label(src)})"}
        for (src, desc), color in color_map.items()
        if (src, desc) in shown
    ]
    return colors, legend_items


# features spanning more residues than this are colored on the cartoon but get no sidechains
SIDECHAIN_MAX_SPAN = 10


def residues_for_sidechains(range_df, seq_len, sources, mutations=None):
    """Sorted residue numbers inside short (<= SIDECHAIN_MAX_SPAN) features of the given rows."""
    residues = set()
    for _, row in _select_rows(range_df, sources, mutations).iterrows():
        start, stop = int(row["start"]), min(int(row["stop"]), seq_len)
        if stop - start + 1 <= SIDECHAIN_MAX_SPAN:
            residues.update(range(max(start, 1), stop + 1))
    return sorted(residues)


def residue_colors_for_topology(range_df, seq_len):
    """Color structure by topology region (Phobius and/or DeepTMHMM) using the
    shared annotation palette. A run may carry either source, or both — both
    are painted, and legend labels keep each row's source distinguishable
    (e.g. Phobius's "Transmembrane" vs. DeepTMHMM's "TMhelix" are different
    words describing the same concept, by design; see
    ~/.claude/plans/i-m-considering-a-large-humble-sun.md).

    Returns (per_residue_colors, legend_items).
    """
    color_map = _annotation_color_map(range_df)
    colors = ["#e8e8e8"] * seq_len
    for _, row in range_df[range_df["source"].isin(TOPOLOGY_SOURCES)].iterrows():
        key = (str(row["source"]), str(row["description"]))
        color = color_map.get(key)
        if color is None:
            continue
        start, stop = int(row["start"]), int(row["stop"])
        stop = min(stop, seq_len)
        colors[start - 1:stop] = [color] * (stop - (start - 1))
    legend_items = [
        {"color": color, "label": f"{desc} ({source_label(src)})"}
        for (src, desc), color in color_map.items()
        if src in TOPOLOGY_SOURCES
    ]
    return colors, legend_items


# 5-stop jet colormap matching the CSS legend gradient (blue→cyan→green→yellow→red)
_JET_STOPS = [
    (0.00, (0,   0,   255)),
    (0.25, (0,   255, 255)),
    (0.50, (0,   255, 0  )),
    (0.75, (255, 255, 0  )),
    (1.00, (255, 0,   0  )),
]


def _jet_hex(t):
    """Return hex color for t ∈ [0,1] using the 5-stop jet gradient."""
    t = max(0.0, min(1.0, t))
    for i in range(len(_JET_STOPS) - 1):
        t0, c0 = _JET_STOPS[i]
        t1, c1 = _JET_STOPS[i + 1]
        if t <= t1:
            f = (t - t0) / (t1 - t0)
            r, g, b = (int(c0[j] + f * (c1[j] - c0[j])) for j in range(3))
            return f"#{r:02x}{g:02x}{b:02x}"
    return "#ff0000"


def residue_colors_jet(seq_len):
    """N→C jet gradient per residue, matching the structure legend CSS gradient."""
    if seq_len <= 1:
        return ["#0000ff"] * max(seq_len, 0)
    return [_jet_hex(i / (seq_len - 1)) for i in range(seq_len)]


def _isoform_class_key(count, n_iso):
    """Classify a residue as 'constitutive' (in every isoform), 'unique' (in only one),
    or 'intermediate' (in some but not all), from its per-isoform presence count."""
    if n_iso <= 0:
        return "intermediate"
    if count >= n_iso:
        return "constitutive"
    if count <= 1:
        return "unique"
    return "intermediate"


def _isoform_presence_counts(iso_result, seq_len):
    """Per-residue count of how many isoforms contain each query position identically."""
    counts = np.zeros(seq_len, dtype=int)
    for iso in iso_result.get("isoforms", []):
        for start, stop in iso.get("present", []):
            lo, hi = max(start, 1) - 1, min(stop, seq_len)
            if hi > lo:
                counts[lo:hi] += 1
    return counts.tolist()


def _parse_patch_description(description):
    """Split a hydrophobic-patch description ('patch0|1.23|area=45.6') into (label, total_hydro).

    The trailing area field (if present) isn't used for coloring yet — ignored here.
    """
    parts = str(description).split("|")
    label = parts[0]
    try:
        total_hydro = float(parts[1]) if len(parts) > 1 else 0.0
    except ValueError:
        total_hydro = 0.0
    return label, total_hydro


def residue_colors_for_patches(range_df, seq_len):
    """Color structure by hydrophobic patch membership, one hue per patch.

    Returns (per_residue_colors, legend_items).
    """
    colors = ["#e8e8e8"] * seq_len
    color_map = _annotation_color_map(range_df)
    patch_rows = range_df[range_df["source"] == "hydrophobic_patch"]
    for _, row in patch_rows.iterrows():
        key = ("hydrophobic_patch", str(row["description"]))
        color = color_map.get(key, "#888888")
        pos = int(row["start"])
        if 1 <= pos <= seq_len:
            colors[pos - 1] = color
    legend_items = [
        {"color": color, "label": _parse_patch_description(desc)[0]}
        for (src, desc), color in color_map.items()
        if src == "hydrophobic_patch"
    ]
    return colors, legend_items


def residue_colors_for_secondary_structure(range_df, seq_len):
    """Color structure by helix / strand / coil from the secondary_structure rows.

    Returns (per_residue_colors, legend_items).
    """
    colors = [SECONDARY_STRUCTURE_COLORS["Coil"]] * seq_len
    rows = range_df[range_df["source"] == "secondary_structure"]
    seen = set()
    # paint each run's residues, clipped to the sequence
    for _, row in rows.iterrows():
        label = str(row["description"])
        color = SECONDARY_STRUCTURE_COLORS.get(label, "#888888")
        for pos in range(max(1, int(row["start"])), min(seq_len, int(row["stop"])) + 1):
            colors[pos - 1] = color
        seen.add(label)
    legend_items = [{"color": SECONDARY_STRUCTURE_COLORS[k], "label": k}
                    for k in ("Helix", "Strand") if k in seen]
    legend_items.append({"color": SECONDARY_STRUCTURE_COLORS["Coil"], "label": "Coil"})
    return colors, legend_items


def residue_colors_for_isoforms(iso_result, seq_len):
    """Color structure by isoform class (constitutive/intermediate/unique), derived from
    each residue's presence count across the chosen isoforms JSON dict.

    Returns (per_residue_colors, legend_items).
    """
    colors = ["#e8e8e8"] * seq_len
    if not iso_result or not iso_result.get("isoforms"):
        return colors, []

    n_iso = len(iso_result["isoforms"])
    counts = _isoform_presence_counts(iso_result, seq_len)
    seen_set = set()
    for pos, count in enumerate(counts):
        if count == 0:
            continue  # no isoform data at this residue; leave default gray
        key = _isoform_class_key(count, n_iso)
        colors[pos] = ISOFORM_CLASS_COLORS.get(key, "#888888")
        seen_set.add(key)

    legend_order = ["constitutive", "intermediate", "unique"]
    legend_items = [
        {"color": ISOFORM_CLASS_COLORS[k], "label": k.capitalize()}
        for k in legend_order if k in seen_set
    ]
    return colors, legend_items


def build_plot_payload(aa_df, range_df, iso_result=None, title="Results", track_names=None,
                       source_versions=None):
    """Serialize plot data for the native canvas renderer (tagsites_set_plot message).

    Returns a dict with lineTracks, rangeFeatures, isoformPane, and title, ready for
    JSON serialization. NaN values in aa_df are converted to None (→ null in JSON).
    """
    # feature-panel rows bottom-up, only those with data (task_definitions.json sources)
    rows = _present_rows(range_df)
    row_of = {s: row_id for row_id, sources, _ in rows for s in sources}
    present_sources = set(range_df["source"]) if range_df is not None and not range_df.empty \
        else set()

    line_tracks = []
    data_max = -float("inf")
    if aa_df is not None:
        colors = assign_task_colors(aa_df)
        for col in aa_df.columns[1:]:  # skip 'pos'
            vals = [None if pd.isna(v) else float(v) for v in aa_df[col]]
            line_tracks.append({"id": col, "name": (track_names or {}).get(col, col),
                                "color": colors.get(col, "#888888"), "values": vals})
            col_max = aa_df[col].dropna().max()
            if pd.notna(col_max):
                data_max = max(data_max, float(col_max))
    y_max = max(1.1, data_max) if data_max > -float("inf") else 1.1

    # hydrophobic patch fill opacity scales with total patch hydrophobicity
    # (min-max normalized across patches present in this run)
    patch_alpha = {}
    if range_df is not None and not range_df.empty:
        patch_rows = range_df[range_df["source"] == "hydrophobic_patch"]
        if not patch_rows.empty:
            totals = {desc: _parse_patch_description(desc)[1] for desc in patch_rows["description"].unique()}
            lo, hi = min(totals.values()), max(totals.values())
            span = hi - lo
            for desc, total in totals.items():
                frac = (total - lo) / span if span > 0 else 1.0
                patch_alpha[desc] = 0.25 + 0.65 * frac  # keep even the weakest patch visible

    range_features = []
    if range_df is not None and not range_df.empty:
        color_map = _annotation_color_map(range_df)
        for _, row in range_df.iterrows():
            src = row["source"]
            if src not in row_of:
                continue
            key = (str(src), str(row["description"]))
            color = color_map.get(key, "#888888")
            desc = str(row["description"])
            if src == "hydrophobic_patch":
                color = _hex_to_rgba(color, patch_alpha.get(desc, 1.0))
                desc = _parse_patch_description(desc)[0]
            elif src == "secondary_structure":
                color = SECONDARY_STRUCTURE_COLORS.get(desc, color)
            range_features.append({
                "source": src,
                "start": int(row["start"]),
                "stop": int(row["stop"]),
                "desc": desc,
                "color": color,
                "row": row_of[src],
                "label": source_label(src),
            })

    return {"title": title, "lineTracks": line_tracks, "rangeFeatures": range_features,
            # each row's tools (label + recorded version) for the row-label tooltip
            "featureRows": [{"id": row_id, "label": label,
                             "tools": [source_tool_info(s, source_versions) for s in sources
                                       if s in present_sources]}
                            for row_id, sources, label in rows],
            "yMax": y_max, "isoformPane": _build_isoform_pane(iso_result, range_df)}


def _intersect_spans(spans_a, spans_b):
    """Intersect two lists of inclusive [start, stop] spans; return list of overlaps."""
    result = []
    for a0, a1 in spans_a:
        for b0, b1 in spans_b:
            lo, hi = max(a0, b0), min(a1, b1)
            if lo <= hi:
                result.append([lo, hi])
    return result


def _build_isoform_pane(iso_result, range_df):
    """Build the isoform-pane payload: one row per isoform, ordered longest-first, with
    query Pfam domains projected onto each isoform's present spans.

    Returns {"isoforms": [...], "exonBoundaries": [...]} — empty when there's <=1 isoform
    (nothing to show; www/tagsites.js hides the pane in that case) unless isoforms are hidden.
    """
    n_hidden = (iso_result or {}).get("n_hidden", 0)
    # keep the pane when only the query is left but others are hidden (it carries the undo hint)
    if not iso_result or (len(iso_result.get("isoforms", [])) <= 1 and not n_hidden):
        return {"isoforms": [], "exonBoundaries": [], "nHidden": 0}

    color_map = _annotation_color_map(range_df) if range_df is not None else {}
    pfam_rows = (range_df[range_df["source"] == "Pfam"]
                 if range_df is not None and not range_df.empty else pd.DataFrame())

    isoforms_sorted = sorted(iso_result["isoforms"], key=lambda x: x.get("length", 0), reverse=True)
    out = []
    for iso in isoforms_sorted:
        domains = []
        for _, row in pfam_rows.iterrows():
            color = color_map.get(("Pfam", str(row["description"])), "#888888")
            span = [[int(row["start"]), int(row["stop"])]]
            for lo, hi in _intersect_spans(iso.get("present", []), span):
                domains.append({"start": lo, "stop": hi, "color": color,
                                "desc": str(row["description"])})
        out.append({
            "label":     iso.get("name") or iso.get("accession") or "",
            "accession": iso.get("accession", ""),
            "key":       iso.get("_key", ""),
            "isQuery":   bool(iso.get("is_query")),
            "present":   iso.get("present", []),
            "skipped":   iso.get("skipped", []),
            "inserts":   iso.get("inserts", []),
            "domains":   domains,
        })
    return {"isoforms": out, "exonBoundaries": iso_result.get("exon_boundaries", []),
            "nHidden": n_hidden}


def _hex_to_rgb(hex_color):
    """Convert '#rrggbb' to (r, g, b) integers."""
    h = hex_color.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)


####FOR PLOTTING ALIGNMENTS

# ClustalX-style amino acid color scheme
CLUSTALX_COLOR_SCHEME = {
    "A": "green",  "I": "green",  "L": "green",  "M": "green",  "V": "green",
    "F": "orange", "Y": "orange", "W": "orange",
    "H": "blue",   "K": "blue",   "R": "blue",
    "D": "red",    "E": "red",
    "S": "magenta", "T": "magenta",
    "N": "cyan",   "Q": "cyan",
    "G": "yellow", "P": "yellow", "C": "yellow",
    "-": "white",  "X": "white",
}


def parse_fasta_alignment(fasta_file):
    """Parse a FASTA alignment file into (headers, sequences) lists."""
    sequences = []
    headers = []
    with open(fasta_file, "r") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            sequences.append(list(record.seq))
            headers.append(record.id)
    return headers, sequences


def color_seq_for_heatmap(seq_mat, color_mapping=None, nan_color="black"):
    """Convert a sequence matrix to numeric z-values for Plotly heatmap rendering."""
    colors = sorted(set(color_mapping.values()))
    n_colors = len(colors)

    edge_color_tuples = []
    color_z_dict = {}
    bin_edges = linspace(0, 1, n_colors + 1)
    for i in range(len(bin_edges) - 1):
        edge_color_tuples.append((bin_edges[i], colors[i]))
        edge_color_tuples.append((bin_edges[i + 1], colors[i]))
        color_z_dict[colors[i]] = (bin_edges[i] + bin_edges[i + 1]) / 2.0

    seq_mat_colors = [
        [color_z_dict[color_mapping[res]] for res in seq]
        for seq in seq_mat
    ]
    return seq_mat_colors, edge_color_tuples


def plot_alignment_matrix(fasta_file, title="alignment title", colormap=None):
    """Build a Plotly Heatmap trace for one alignment FASTA file."""
    headers, sequences = parse_fasta_alignment(fasta_file)
    if colormap is None:
        colormap = CLUSTALX_COLOR_SCHEME
    dat_colors, scale_tuples = color_seq_for_heatmap(sequences, colormap)

    return go.Heatmap(
        z=dat_colors[::-1],
        y=headers[::-1],
        text=sequences[::-1],
        texttemplate="%{text}",
        colorscale=scale_tuples,
        autocolorscale=False,
        showlegend=False,
        hoverinfo="skip",
        x0=1, dx=1,
    )


def make_alignment_subplots(fasta_file_list, title=""):
    """Combine multiple alignment FASTA files into a stacked Plotly figure."""
    fa_lengths = []
    aln_heatmaps = []
    for fasta_file in fasta_file_list:
        fa_lengths.append(len(parse_fasta_alignment(fasta_file)[0]))
        aln_heatmaps.append(plot_alignment_matrix(fasta_file, title))

    fig = make_subplots(
        rows=len(fasta_file_list), cols=1,
        row_heights=[5 * x for x in fa_lengths]
    )
    for i, hm in enumerate(aln_heatmaps):
        fig.add_trace(hm, row=i + 1, col=1)

    fig.update_traces(showscale=False)
    fig.update_xaxes({"fixedrange": False})
    fig.update_yaxes({"tickfont_size": 8, "fixedrange": True})
    fig.update_layout(title=title, showlegend=False)
    return fig
