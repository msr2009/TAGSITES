"""task_registry.py — load task_definitions.json and expose accessor helpers.

No Shiny imports; safe to use from both the app (via config.py) and standalone
CLI scripts (run_tag_sites_from_json.py, task_runners.py).
"""
import json
from pathlib import Path

# task_definitions.json lives one level above scripts/
_ROOT = Path(__file__).parent.parent
REGISTRY_PATH = str(_ROOT / "task_definitions.json")

try:
    _REG = json.load(open(REGISTRY_PATH))
except FileNotFoundError:
    raise RuntimeError(f"Could not find task_definitions.json at {REGISTRY_PATH}")

# top-level sections
TASK_DEFS         = _REG["tasks"]
GLOBAL_DEFAULTS   = _REG.get("global_defaults", {})
GLOBAL_TOOLTIPS   = _REG.get("global_tooltips", {})
DEFAULT_TASKS     = _REG.get("default_tasks", [])

# derived lists
AVAILABLE_TASKS   = list(TASK_DEFS)
SELECTABLE_TASKS  = [t for t, d in TASK_DEFS.items() if d.get("selectable", True)]

# canonical set of keys that belong in the global block, not per-task args
GLOBAL_KEYS = {
    "email", "working_dir", "run_name", "input_file",
    "pdb", "scripts_folder", "genomic_file", "selected_sites", "taxid",
}

# --- per-type accessors ---

def task_defaults(task_type):
    """Return {param: default_value} for all params of task_type."""
    return {p: cfg["default"] for p, cfg in TASK_DEFS[task_type]["params"].items()}


def task_choices(task_type):
    """Return {param: [choices]} for params that have a dropdown; others absent."""
    return {
        p: cfg["choices"]
        for p, cfg in TASK_DEFS[task_type]["params"].items()
        if "choices" in cfg
    }


def task_tooltips(task_type):
    """Return {param: tooltip_string} for params that have a tooltip."""
    return {
        p: cfg["tooltip"]
        for p, cfg in TASK_DEFS[task_type]["params"].items()
        if cfg.get("tooltip")
    }


def task_hidden(task_type):
    """Return set of param names that should not appear in the UI form."""
    return {p for p, cfg in TASK_DEFS[task_type]["params"].items() if cfg.get("hidden")}


def task_script(task_type):
    """Return the script filename (basename only) for task_type."""
    return TASK_DEFS[task_type]["script"]


def task_output_suffix(task_type):
    """Return the output file suffix (e.g. '.jsd') for task_type."""
    return TASK_DEFS[task_type]["output_suffix"]


def task_companions(task_type):
    """Return {companion_key: suffix} for sidecar output files, or {}."""
    return TASK_DEFS[task_type].get("companions", {})


def companion_path(output_path, task_type, companion_key):
    """Derive a companion file path by swapping the task's output_suffix for companion_key's suffix."""
    base_suffix   = task_output_suffix(task_type)
    comp_suffix   = task_companions(task_type).get(companion_key, "")
    if not comp_suffix or not output_path.endswith(base_suffix):
        return ""
    return output_path[: -len(base_suffix)] + comp_suffix


def result_type(task_type):
    """Return 'continuous', 'range', or 'none' for task_type."""
    return TASK_DEFS[task_type].get("result_type", "none")


def default_task_label(entry):
    """Label for a default_tasks entry — explicit, else the rank it scopes to."""
    return entry.get("label") or entry.get("taxid_from_rank", entry["type"]).upper()


# --- continuous-track labels (Results plot, Color-by, legend) ---

def track_labels(task_type):
    """Return {column_suffix: label template} for a task's continuous tracks, or {}."""
    return TASK_DEFS.get(task_type, {}).get("track_labels", {})


def fixed_tracks(task_type):
    """Return {column: label} for a task's fixed-name continuous columns, or {}."""
    return TASK_DEFS.get(task_type, {}).get("fixed_tracks", {})


# --- range-row sources (feature panel, structure colouring, legends, hover) ---

SOURCES = _REG.get("sources", {})
SOURCE_GROUPS = _REG.get("source_groups", {})
UNKNOWN_SOURCE_COLOR = "#888888"


def source_label(source):
    """Display label for a range-row source key; the key itself when unregistered."""
    return SOURCES.get(source, {}).get("label", str(source))


def source_tool(source):
    """Tool description for a source's row-label tooltip; its label when none is given."""
    return SOURCES.get(source, {}).get("tool") or source_label(source)


def source_color(source):
    """Fallback colour for a source key; grey when unregistered or uncoloured."""
    return SOURCES.get(source, {}).get("color") or UNKNOWN_SOURCE_COLOR


def source_colors():
    """Return {source: colour} for every registered source."""
    return {s: source_color(s) for s in SOURCES}


def sources_in_group(group):
    """Source keys belonging to a group (e.g. 'topology'), in registry order."""
    return tuple(s for s, m in SOURCES.items() if group in m.get("groups", []))


def group_label(group):
    """Display label for a source group (e.g. 'topology' -> 'Topology')."""
    return SOURCE_GROUPS.get(group, group.capitalize())


def palette_sources():
    """Sources whose annotations each get a unique colour from the shared palette."""
    return {s for s, m in SOURCES.items() if m.get("palette", True)}


def paint_order():
    """Painted sources ordered lowest priority first, so later ones land on top."""
    painted = [(m["paint"], i, s) for i, (s, m) in enumerate(SOURCES.items()) if "paint" in m]
    return [s for _, _, s in sorted(painted)]


def panel_rows():
    """Feature-panel rows bottom-up: [(row_id, [source keys sharing it]), ...]."""
    rows = {}
    for s, m in SOURCES.items():
        # panel: false sources (query_insertion) have no row
        if m.get("panel", True):
            rows.setdefault(m.get("row", s), []).append(s)
    return list(rows.items())
