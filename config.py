import os
from pathlib import Path
import sys

# add scripts/ to path so task_registry is importable without installing
_ROOT = Path(__file__).parent
sys.path.insert(0, str(_ROOT / "scripts"))

from task_registry import (
    TASK_DEFS, GLOBAL_DEFAULTS, GLOBAL_TOOLTIPS, DEFAULT_TASKS,
    AVAILABLE_TASKS, SELECTABLE_TASKS, GLOBAL_KEYS,
    task_defaults, task_choices, task_tooltips, task_hidden,
    task_script, task_output_suffix, task_companions, companion_path, result_type,
    default_task_label,
)

# species → NCBI taxid; "Other (search...)" is a sentinel for dynamic search.
# Every species listed here has a UCSC assembly in offtarget.config.json's blat
# block, so the fast region off-target screen covers all of them. E. coli was
# dropped from the defaults for want of one; it still works via "Other (search...)",
# which is why its ENA division and Ensembl slug fast-path are both still present.
DEFAULT_SPECIES = {
    "Homo sapiens":             9606,
    "Mus musculus":             10090,
    "Rattus norvegicus":        10116,
    "Danio rerio":              7955,
    "Drosophila melanogaster":  7227,
    "Caenorhabditis elegans":   6239,
    "Xenopus tropicalis":       8364,
    "Saccharomyces cerevisiae": 559292,
    "Other (search...)":        None,
}

# derive result-type dicts from the registry instead of maintaining separate lists
RESULTS_TYPE_DICT = {
    "CONTINUOUS": [t for t in TASK_DEFS if TASK_DEFS[t].get("result_type") == "continuous"],
    "RANGE":      [t for t in TASK_DEFS if TASK_DEFS[t].get("result_type") == "range"],
}

# derive per-analysis color palettes from the registry
ANALYSIS_COLORS = {t: d["colors"] for t, d in TASK_DEFS.items() if "colors" in d}

# hydrophobic-patch score is a companion of plddt, not its own task, so it has
# no entry in TASK_DEFS; give it a palette here so it doesn't fall back to gray
ANALYSIS_COLORS["hydrophobic"] = ["#b2182b", "#2166ac", "#762a83"]

# line colors for the continuous Results tracks: one shared categorical palette assigned in
# track order (utils/results.assign_task_colors), so no two of the first eight tracks share a
# color whatever their analysis type; a ninth track starts the cycle again. Eight hues in this
# fixed order pass a colorblind-separation check (worst adjacent CVD ΔE 9.1, normal-vision
# ΔE 19.6 on a light surface); ANALYSIS_COLORS still drives per-type gradients.
PLOT_LINE_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100",
                    "#e87ba4", "#008300", "#6250d6", "#e34948"]

# phastCons is a sidecar of the reagents task (phastcons_track.py), not its own task;
# register it as a continuous track type so plotting and scoring criteria
# (scores.config.json params.analysis: "phastcons") can find the PHASTCONS_phastcons column
ANALYSIS_COLORS["phastcons"] = ["#1b7837", "#5aae61", "#00441b"]
RESULTS_TYPE_DICT["CONTINUOUS"].append("phastcons")

# stable colors for domain/annotation sources (not task-type-keyed, stays in config)
DOMAIN_SOURCE_COLORS = {
    "Phobius":      "#9467bd",   # purple
    "DeepTMHMM":    "#e377c2",   # pink — DeepTMHMM 1.0 topology, sits alongside Phobius
    "DeepTMHMM2":   "#e377c2",   # same pink — DeepTMHMM2 (BioLib or local GPU backend)
    "Pfam":         "#17becf",   # teal
    "modification": "#d62728",   # red
    "UniProt":      "#795548",   # brown — blocking features (lipidation, propeptide, ...)
    "UniProt_site": "#8d6e63",   # lighter brown — informational features (binding site, motif, ...)
    "UniProt_disorder": "#bcaaa4",  # palest brown — disordered Regions, split out of UniProt_site
    "secondary_structure": "#d81b60",
    "query_insertion": "#2e7d32",   # green — query residues most orthologs lack (conservation gaps)
}

# secondary structure (pLDDT task's .ss.txt companion, scripts/dssp_numpy.py): fixed colors
# per state, PyMOL-like, so helix / strand read the same in every run and on the structure
SECONDARY_STRUCTURE_COLORS = {
    "Helix":  "#d81b60",   # magenta
    "Strand": "#ffb300",   # amber
    "Coil":   "#e8e8e8",   # structure view only; coil has no range rows
}

# sources that describe protein topology (transmembrane/signal/orientation) — a run
# may carry several; see utils/results.py and utils/tag_filters.py. Each label is the
# exact predictor that wrote the rows (scripts/topology_labels.py)
TOPOLOGY_SOURCES = ("Phobius", "DeepTMHMM", "DeepTMHMM2")

# EBI health banner above the main tabs (scripts/ebi_health.py). Off by default: the
# app never probes EBI on its own; the check stays available as
# `python scripts/ebi_health.py`. TAGSITES_EBI_BANNER=1 turns it on for one launch
# (local use; shinyapps.io never sets it)
EBI_HEALTH_BANNER = os.environ.get("TAGSITES_EBI_BANNER") == "1"

# isoform classification colors (constitutive → green, intermediate → amber, unique → red)
ISOFORM_CLASS_COLORS = {
    "constitutive": "#00c020",
    "intermediate": "#7bafd4",
    "unique":       "#e81010",
}

# EXCLUDE_ARGS: union of all hidden params across all task types + "output".
# Kept for backward compatibility with any call sites not yet migrated to task_hidden().
EXCLUDE_ARGS = list(
    {"output"} | {p for t in TASK_DEFS for p in task_hidden(t)}
)

# convenience: the full in-memory task parameter map (used by setup_server for now)
# maps task_type -> {"params": {name: {default, choices?, tooltip?, hidden?}}, ...}
TASK_PARAMETERS = TASK_DEFS

