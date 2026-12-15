"""
topology_labels.py

The source column of a topology row names the exact predictor that wrote it: "DeepTMHMM"
for DeepTMHMM 1.0 (topology_deeptmhmm.py), "DeepTMHMM2" for DeepTMHMM2 (topology_remote.py
on BioLib, topology_deeptmhmm2.py locally). That string is what the Results panes show.

Files and database rows written before this split carry "DeepTMHMM" whatever the model;
relabel_legacy() fixes them on read from the provenance each one already records (a task
file's .meta.json, a cache's or database's _meta.json "runs" list). No dependencies, so the
app, the scripts and the database code can all import it.
"""

SOURCE_BY_MODEL = {"v1": "DeepTMHMM", "v2": "DeepTMHMM2"}
LEGACY_SOURCE = "DeepTMHMM"


def source_for_model(model):
    """Topology source label for a DeepTMHMM model id ("v1" or "v2")."""
    return SOURCE_BY_MODEL.get(model, LEGACY_SOURCE)


def model_from_meta(meta):
    """'v2' if a task .meta.json or cache/database _meta.json records DeepTMHMM2, else None."""
    if not isinstance(meta, dict):
        return None
    # task sidecars: "tool" (every backend now), and before that topology_remote.py's "app"
    # and topology_deeptmhmm2.py's "model"
    for key in ("tool", "app", "model"):
        if "DeepTMHMM2" in str(meta.get(key, "")):
            return "v2"
    # cache _meta.json (and its copy in the database meta table): the last run's model
    runs = meta.get("runs")
    if isinstance(runs, list) and runs and isinstance(runs[-1], dict):
        if runs[-1].get("model") == "v2":
            return "v2"
    return None


def relabel_legacy(source, model):
    """Return the exact-tool label for a row's source, given the model that wrote it."""
    if source == LEGACY_SOURCE and model == "v2":
        return SOURCE_BY_MODEL["v2"]
    return source
