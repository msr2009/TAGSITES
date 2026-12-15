from shiny import reactive, ui, render, module
import base64, json, os, re, time
from modules.json_card import json_upload_card as _json_upload_card

from utils.results import (
    cached_load,
    load_data_from_json,
    load_run_metadata,
    run_display_title,
    load_reagents_df,
    build_plot_payload,
    assign_task_colors,
    residue_colors_for_track,
    residue_colors_for_annotations,
    residues_for_sidechains,
    DOMAIN_STRUCT_SOURCES, SITES_STRUCT_SOURCES, MUTATION_SOURCES, _select_rows,
    residue_colors_for_topology,
    residue_colors_for_isoforms,
    residue_colors_for_patches,
    residue_colors_for_secondary_structure,
    residue_colors_jet,
    _guess_analysis_type,
    _pick_gradient_cmap,
    _build_isoform_pane,
    _VIRIDIS, _PLASMA, _COOL, _BWR, _GRAYS, BLAST_CMAP_MAX,
)
from utils.scoring import (
    score_tag_sites, failed_flags, mask_reasons, score_cmap_hex, score_max,
    load_scoring_config, pick_suggested_regions, position_mask_criterion, with_extra_criteria,
    unmask_checked_topology, lift_hard_masks, range_positions,
    assess_terminus, terminus_params, terminus_warns, guide_near,
)
from utils.tag_filters import isoform_key, isoform_allowed_positions, topology_tag_allowed_positions
from config import RESULTS_TYPE_DICT, DOMAIN_SOURCE_COLORS, TOPOLOGY_SOURCES
from scripts.task_registry import group_label

# color for residues masked outright (issue #38) — distinct from the white->green
# score gradient; must match the client-side MASKED_HEX in www/tagsites.js
_MASKED_HEX = "#d9b3b3"


def _safe_id(s):
    """Strip non-alphanumeric characters for use in a Shiny input ID."""
    return re.sub(r'[^A-Za-z0-9]', '_', str(s))


# pLDDT 4-band legend items (values stored 0-1 after /100 at load time)
_PLDDT_LEGEND = [
    {"color": "#0053D6", "label": "Very high (≥0.90)"},
    {"color": "#65CBF3", "label": "Confident (0.70–0.90)"},
    {"color": "#FFDB13", "label": "Low (0.50–0.70)"},
    {"color": "#FF7D45", "label": "Very low (<0.50)"},
]


def _build_colors_and_legend(track, task_name, scheme, aa_df, range_df, seq_len, hex_color,
                             iso_result=None, track_names=None):
    """Single entry point: compute per-residue structure colors AND the matching legend.

    Returns (colors, legend) where legend is a dict ready for JSON serialization,
    or (None, None) when the track cannot be resolved.
    """
    # ── Annotation coloring (domains / modifications / topology) ─────────────────
    if track in ("__domains__", "__sites__", "__mutations__"):
        if range_df is None or not seq_len:
            return None, None
        sources, mutations = _ANNOTATION_SCHEMES[track]
        colors, items = residue_colors_for_annotations(range_df, seq_len, sources, mutations)
        return colors, {"type": "categorical", "items": items}

    if track == "__topology__":
        if range_df is None or not seq_len:
            return None, None
        colors, items = residue_colors_for_topology(range_df, seq_len)
        return colors, {"type": "categorical", "items": items}

    if track == "__isoforms__":
        if iso_result is None or not seq_len:
            return None, None
        colors, items = residue_colors_for_isoforms(iso_result, seq_len)
        return colors, {"type": "categorical", "items": items}

    if track == "__hydrophobic_patch__":
        if range_df is None or not seq_len:
            return None, None
        colors, items = residue_colors_for_patches(range_df, seq_len)
        return colors, {"type": "categorical", "items": items}

    if track == "__secondary_structure__":
        if range_df is None or not seq_len:
            return None, None
        colors, items = residue_colors_for_secondary_structure(range_df, seq_len)
        return colors, {"type": "categorical", "items": items}

    # ── Continuous track coloring ────────────────────────────────────────────────
    if aa_df is None or task_name not in aa_df.columns:
        return None, None

    colors = residue_colors_for_track(aa_df, task_name, hex_color)

    # pLDDT categorical (4-band) — excludes SASA
    if _guess_analysis_type(task_name) == "plddt" and not task_name.endswith("_sasa"):
        legend = {"type": "categorical", "items": _PLDDT_LEGEND}
    else:
        _CMAP_NAMES = {
            id(_VIRIDIS): "viridis", id(_PLASMA): "plasma",
            id(_COOL): "cool",       id(_BWR): "bwr",
            id(_GRAYS): "grays",
        }
        cmap = _pick_gradient_cmap(task_name)
        cmap_name = _CMAP_NAMES.get(id(cmap), "viridis")
        # hydrophobic exposure uses named endpoints instead of 0/1
        vmin, vmax = ("polar", "hydrophobic") if cmap is _BWR else (0, 1)
        if cmap is _VIRIDIS:
            vmax = f"≥{BLAST_CMAP_MAX}"
        legend = {"type": "gradient", "label": (track_names or {}).get(task_name, task_name), "vmin": vmin, "vmax": vmax,
                  "cmap": cmap_name}

    return colors, legend


# topology labels (Phobius / DeepTMHMM) whose Tag checkbox starts unchecked (masked)
_TOPOLOGY_DEFAULT_OFF = {"Signal peptide", "Transmembrane", "signal", "TMhelix",
                         "transit_peptide", "reentrant"}
# batch app: topology labels set by the Site filters' signal / transmembrane switches
# (dropped from the topology Tag matrix there), and the hard-mask descriptions each lifts
_SIGNAL_LABELS = {"Signal peptide", "signal", "transit_peptide"}
_TM_LABELS = {"Transmembrane", "TMhelix", "reentrant"}
_SIGNAL_LIFT = {"Signal peptide", "signal", "Transit peptide", "transit_peptide"}
_TM_LIFT = {"Transmembrane", "TMhelix", "reentrant"}
# defaults of the batch site filters missing from older batch files
_INSIDE_LABELS = {"Cytoplasmic", "inside"}
_OUTSIDE_LABELS = {"Non-cytoplasmic", "outside"}
# n_suggested is deliberately absent: a missing value resolves to 0 here, and _suggest
# then lets scores.config.json's site_selection.max_sites decide, so the cap lives in
# one place rather than being duplicated per app
_FILTER_DEFAULTS = {"mask_signal": True, "mask_tm": True, "mask_inside": False,
                    "mask_outside": False, "nterm_policy": "warn", "cterm_policy": "warn"}


# annotation color-by tracks → (sources, mutations filter; see residue_colors_for_annotations).
# Sources come from task_definitions.json's source groups; the track id names the group
_ANNOTATION_SCHEMES = {
    "__domains__":   (DOMAIN_STRUCT_SOURCES, None),
    "__sites__":     (SITES_STRUCT_SOURCES, False),
    "__mutations__": (MUTATION_SOURCES, True),
}


@module.server
def results_server(input, output, session, shared_json, shared_sites, shared_results_trigger=None,
                   auto_suggest=False, loaded_path=None, site_filters=None, kept_sites=None,
                   shared_regions=None):
    """Results tab. auto_suggest (batch app) ignores the run's saved selected_sites and selects
    freshly computed suggestions on every load, except where kept_sites(run_json_path) returns
    a list (the batch's accepted sites). loaded_path, when given, is set to the run JSON path
    once its sites are set.

    site_filters (batch app): reactive.Value of {"n_suggested", "no_nterm", "no_cterm",
    "guide_within", "constitutive_only"}: how many sites to suggest, and the defaults of the
    Site filters switches in Advanced / Rescoring. Like every restriction there, they mask suggestions and scoring only — any
    site can still be added by hand and gets reagents.
    """

    # ── Per-run data ────────────────────────────────────────────────────────────
    aa_data       = reactive.Value()     # continuous scores DataFrame
    range_data    = reactive.Value()     # range annotations DataFrame
    iso_data      = reactive.Value(None) # isoforms JSON dict (see derive_isoforms.py), or None
    reagents_data = reactive.Value(None) # reagents-TSV subset used for scoring (see load_reagents_df)
    aln_meta      = reactive.Value([])   # list of (path, task_name, params)
    run_name      = reactive.Value(None)
    run_meta      = reactive.Value({})   # {query_seq, pdb_path, seq_len}
    task_colors   = reactive.Value({})   # task_name → hex color (stable across renders)
    # bumped once per _do_load; lets _push_rescore skip the redundant incremental send
    # that would otherwise immediately follow the full tagsites_set_plot on load. A
    # plain mutable counter, NOT a reactive.Value: _do_load runs inside the
    # auto_load_results effect, and a reactive.Value read-then-written by the same
    # effect that produced it (x.set(x.get() + 1)) is a classic Shiny self-invalidation
    # loop — the effect becomes a dependent of the very value it just changed, so it
    # reruns forever. _push_rescore only needs this as a plain, non-reactive marker.
    _plot_epoch = [0]

    # ── Color-by choices (drives the button row above the structure) ────────────
    color_by_choices = reactive.Value({})  # val → label dict, populated on load

    # canonical on-disk path (not the Shiny upload temp path) — used for saves
    json_path = reactive.Value(None)

    # set by _do_load when auto_suggest is on and the run has no saved sites
    _suggest_pending = reactive.Value(False)

    # confirm-to-override tokens for the two terminus buttons: None, or
    # {"run": key, "tier": str, "t": monotonic}. A token rather than a bool so a stale arm
    # cannot survive a protein switch or a rescoring change even if a clear path is missed.
    _term_armed = {"N": reactive.Value(None), "C": reactive.Value(None)}

    # ── Advanced / Rescoring: isoform + topology restrictions (session-only) ────

    def _checked(cid, default=True):
        """Value of a dynamically rendered checkbox, or `default` before it exists."""
        try:
            v = input[cid]()
        except Exception:
            return default
        return default if v is None else bool(v)

    def _topology_default(lbl):
        """Default Tag state of a topology label: off (masked) for signal/transmembrane."""
        return lbl not in _TOPOLOGY_DEFAULT_OFF

    def _topology_rows():
        """The current run's topology rows (Phobius and/or DeepTMHMM), or None if
        range_data isn't loaded/has none."""
        range_df = range_data.get()
        if range_df is None or range_df.empty:
            return None
        topology = range_df[range_df["source"].isin(TOPOLOGY_SOURCES)]
        return topology if not topology.empty else None

    def _topology_labels():
        """Distinct topology labels (Phobius and/or DeepTMHMM) present in the current
        run, in first-seen order."""
        topology = _topology_rows()
        return list(dict.fromkeys(topology["description"])) if topology is not None else []

    def _topology_sources_present():
        """Distinct topology sources present in the current run, sorted."""
        topology = _topology_rows()
        return sorted(set(topology["source"])) if topology is not None else []

    def _filter_default(key):
        """Batch default of one site filter (False/0 in the single-protein app)."""
        if site_filters is None:
            return False
        val = (site_filters.get() or {}).get(key)
        return _FILTER_DEFAULTS.get(key, False) if val is None else val

    def _mask_on(key):
        """Current state of a batch annotation-mask switch (its batch default before render)."""
        return _checked("filt_" + key, bool(_filter_default(key)))

    def _suggestable_termini():
        """Termini the ladder lets through, as terminus_offers wants them.

        `warns` already folds in the tier, the batch's N/C policy and the user's own
        position masks, so a terminus that would need the confirm-twice click is never
        suggested here.
        """
        with reactive.isolate():
            info = terminus_info()
        return [{"end": end, "pos": v["pos"]} for end, v in info.items()
                if v.get("pos") and not v.get("warns")]

    def _suggest_regions(scores):
        """Offered regions with their picked residue; n_suggested caps how many (config's if unset).

        The cap counts internal regions only: termini come with their own quota (see
        utils.scoring.terminus_offers), so asking for 3 sites on a protein with two clean
        ends offers 5.
        """
        n = int(_filter_default("n_suggested") or 0)
        termini = _suggestable_termini()
        return (pick_suggested_regions(scores, max_sites=n, termini=termini) if n
                else pick_suggested_regions(scores, termini=termini))

    def _suggest(scores):
        """The sites to commit: one per region, capped by n_suggested (config's if unset).

        _suggest_regions returns every region so the plot can outline the alternatives;
        only the chosen ones become committed sites and get reagents built.
        """
        return [r["pos"] for r in _suggest_regions(scores) if r["chosen"]]

    def _site_filter_masks(seq_len):
        """Extra mask criteria from the Site filters switches (batch app only)."""
        if site_filters is None or not seq_len:
            return []
        out = []
        if _checked("filt_no_nterm", bool(_filter_default("no_nterm"))):
            out.append(position_mask_criterion({1}, "user_no_nterm", "N-terminus"))
        if _checked("filt_no_cterm", bool(_filter_default("no_cterm"))):
            out.append(position_mask_criterion({seq_len}, "user_no_cterm", "C-terminus"))
        within = int(_filter_default("guide_within") or 0)
        if within and _checked("filt_guide_within", True):
            rg = reagents_data.get()
            near = set()
            if rg is not None and not rg.empty:
                best = rg.groupby("residue_index")["distance"].min()
                near = {int(r) for r, d in best.items() if d <= within}
            out.append(position_mask_criterion(set(range(1, seq_len + 1)) - near,
                                               "user_guide_within",
                                               "no guide within {} bp".format(within)))
        rng = range_data.get()
        # annotation masks: every residue inside a domain / a UniProt site annotation
        if _mask_on("mask_domain"):
            out.append(position_mask_criterion(
                range_positions(rng, DOMAIN_STRUCT_SOURCES, seq_len), "user_domain", "in domain"))
        if _mask_on("mask_uniprot"):
            out.append(position_mask_criterion(
                range_positions(rng, {"UniProt_site"}, seq_len), "user_uniprot_site",
                "UniProt site"))
        return out

    @reactive.calc
    def user_filter_spec():
        """(visible_keys, tagged_keys, constitutive, checked_topology) from the advanced controls."""
        isoforms = (iso_data.get() or {}).get("isoforms", [])
        visible_keys, tagged_keys = set(), set()
        for i, iso in enumerate(isoforms):
            k = isoform_key(iso, i)
            if _checked(f"iso_show_{_safe_id(k)}", True):
                visible_keys.add(k)
            if _checked(f"iso_tag_{_safe_id(k)}", True):
                tagged_keys.add(k)
        constitutive = _checked("iso_constitutive_only", _filter_default("constitutive_only"))
        checked_topology = {lbl for lbl in _topology_labels()
                            if _checked(f"topology_tag_{_safe_id(lbl)}", _topology_default(lbl))}
        if site_filters is not None:
            # batch app: these labels follow the Site filters switches, not the matrix
            for labels, key in ((_SIGNAL_LABELS, "mask_signal"), (_TM_LABELS, "mask_tm"),
                                (_INSIDE_LABELS, "mask_inside"),
                                (_OUTSIDE_LABELS, "mask_outside")):
                present = labels & set(_topology_labels())
                checked_topology -= present
                if not _mask_on(key):
                    checked_topology |= present
        return visible_keys, tagged_keys, constitutive, checked_topology

    def _stamp_keys(iso_result, n_hidden=0):
        """Copy of iso_result with each isoform tagged by its checkbox key and the hidden count."""
        isoforms = [{**iso, "_key": isoform_key(iso, i)}
                    for i, iso in enumerate(iso_result.get("isoforms", []))]
        return {**iso_result, "isoforms": isoforms, "n_hidden": n_hidden}

    def _visible_iso_result():
        """iso_data with hidden isoforms filtered out (the query isoform is never hidden)."""
        iso_result = iso_data.get()
        if not iso_result:
            return iso_result
        visible_keys, _, _, _ = user_filter_spec()
        stamped = _stamp_keys(iso_result)["isoforms"]
        # keep the query isoform and every isoform whose Show box is checked
        shown = [iso for iso in stamped if iso.get("is_query") or iso["_key"] in visible_keys]
        return {**iso_result, "isoforms": shown, "n_hidden": len(stamped) - len(shown)}

    @reactive.calc
    def site_scores():
        """Tag-site scores for the loaded run under the current advanced-panel filters.

        Returns (scores_df, merged_config) — the merged config (base + any synthesized
        user-restriction criteria) must be reused by every mask_reasons()/failed_flags()
        call downstream, or the tooltip silently loses the user-restriction labels.
        """
        aa_df, range_df = aa_data.get(), range_data.get()
        meta = run_meta.get() or {}
        seq_len = meta.get("seq_len", 0)
        cfg = load_scoring_config()  # reloaded each time so config edits take effect

        isoforms = (iso_data.get() or {}).get("isoforms", [])
        visible_keys, tagged_keys, constitutive, checked_topology = user_filter_spec()
        all_topology = set(_topology_labels())
        # checking Signal peptide / Transmembrane lifts the config's hard mask on them
        cfg = unmask_checked_topology(cfg, checked_topology)
        if site_filters is not None:
            # batch app: a switched-off signal / TM mask also lifts the config's hard mask
            # (UniProt Signal / Transit peptide, Transmembrane), topology data or not
            lifted = (set() if _mask_on("mask_signal") else _SIGNAL_LIFT) | \
                     (set() if _mask_on("mask_tm") else _TM_LIFT)
            cfg = lift_hard_masks(cfg, lifted)
        all_positions = set(range(1, seq_len + 1))

        # isoform and topology restrictions are computed independently and each becomes
        # its own mask criterion; since mask criteria OR together (any firing masks the
        # position), the net effect is exactly their intersection — same as ANDing the
        # two restrictions directly
        extra = []
        iso_allowed = isoform_allowed_positions(isoforms, visible_keys, tagged_keys,
                                                constitutive, seq_len)
        if iso_allowed is not None:
            label = "not constitutive" if constitutive else "not in selected isoforms"
            extra.append(position_mask_criterion(all_positions - iso_allowed,
                                                  "user_isoform_mask", label))
        topo_allowed = topology_tag_allowed_positions(range_df, all_topology, checked_topology, seq_len)
        if topo_allowed is not None:
            label = ("no topology tagged" if not checked_topology
                     else "outside " + ", ".join(sorted(checked_topology)))
            extra.append(position_mask_criterion(all_positions - topo_allowed,
                                                  "user_topology_mask", label))
        extra += _site_filter_masks(seq_len)
        cfg = with_extra_criteria(cfg, extra)

        scores_df = score_tag_sites(aa_df, range_df, meta.get("query_seq", ""),
                                    reagents_data.get(), cfg)
        return scores_df, cfg

    @reactive.calc
    def terminus_info():
        """Three-tier verdict for both termini, keyed "N"/"C" (see utils.scoring)."""
        scores, cfg = site_scores()
        seq_len = (run_meta.get() or {}).get("seq_len", 0)
        out = {}
        for end in ("N", "C"):
            # the merged cfg, not a fresh load: mask labels come from the user-restriction
            # criteria too (see site_scores' docstring)
            v = assess_terminus(scores, range_data.get(), seq_len, end, cfg,
                                tracks=aa_data.get())
            # "block" needs no case here: it adds a position mask (see _site_filter_masks),
            # which user_* already makes a masked tier. Only "allow" overrides, and not when
            # the per-protein Review switch has masked this end anyway
            low = end.lower()
            allow = (_filter_default(f"{low}term_policy") == "allow"
                     and not _checked(f"filt_no_{low}term", bool(_filter_default(f"no_{low}term"))))
            v["warns"] = False if allow else terminus_warns(v, cfg)
            # a terminus with no guide near it is still offered, but as an outline rather
            # than a committed site: unlike a region there is nowhere to move for a better
            # cut, so the readout says so (see utils.scoring.terminus_offers)
            v["guide_bp"] = terminus_params(cfg)["suggest_guide_bp"]
            v["guide_near"] = guide_near(scores, v["pos"], v["guide_bp"])
            out[end] = v
        return out

    def _run_key():
        """Identity of the loaded run, so an arm token cannot outlive a protein switch."""
        return (run_name.get(), (run_meta.get() or {}).get("seq_len"))

    def _try_add_terminus(end):
        """Add a terminus, or warn and arm it when its tier is one the config warns about."""
        with reactive.isolate():
            info = terminus_info().get(end) or {}
            pos, armed = info.get("pos", 0), _term_armed[end].get()
            timeout = terminus_params(site_scores()[1])["arm_timeout_s"]
            key = _run_key()
        if not pos:
            return
        ok = (armed is not None and armed["run"] == key and armed["tier"] == info["tier"]
              and time.monotonic() - armed["t"] <= timeout)
        # first click on a flagged terminus explains itself and adds nothing; the site is
        # never withheld, it just takes a deliberate second click
        if info.get("warns") and not ok:
            _term_armed[end].set({"run": key, "tier": info["tier"], "t": time.monotonic()})
            ui.notification_show(
                "{}-terminus is {}: {}. Click “Add {}-term” again to tag it anyway.".format(
                    end, info["tier"], "; ".join(info.get("reasons") or ["flagged"]), end),
                type="warning", duration=timeout, id=session.ns(f"term_warn_{end}"))
            return
        _term_armed[end].set(None)
        shared_sites.set(sorted(set(shared_sites.get()) | {pos}))

    # ── Load results ────────────────────────────────────────────────────────────

    async def _do_load(json_content):
        """Parse a loaded JSON dict and push all results to the UI."""
        # cached_load is a pass-through unless the batch app enabled the load cache
        aa_df, range_df, alns, iso_result = cached_load(
            "data", json_content, load_data_from_json, RESULTS_TYPE_DICT)
        meta = cached_load("meta", json_content, load_run_metadata)
        aa_data.set(aa_df)
        range_data.set(range_df)
        aln_meta.set(alns)
        iso_data.set(iso_result)
        run_name.set(json_content["global"]["run_name"])
        run_meta.set(meta)
        task_colors.set(assign_task_colors(aa_df) if aa_df is not None else {})
        # a terminus armed on the previous protein must never carry over (batch app)
        for _armed in _term_armed.values():
            _armed.set(None)

        # tag-site suggestion scoring (see utils/scoring.py, issue #32) — reagents
        # data is optional and only present once the Reagents task has run; site_scores()
        # itself reloads scores.config.json each call so config edits take effect without
        # restarting the app
        reagents_data.set(cached_load("reagents", json_content, load_reagents_df))

        # build color-by button choices, grouped by analysis type (BLAST jobs together,
        # then pLDDT jobs together) rather than left in raw column order
        # pLDDT tracks use the standard AlphaFold 4-band categorical scheme only
        choices = {"(none)": "N→C"}
        if aa_df is not None:
            blast_cols, plddt_cols, other_cols = [], [], []
            for col in aa_df.columns[1:]:
                if _guess_analysis_type(col) == "blast":
                    blast_cols.append(col)
                elif _guess_analysis_type(col) == "plddt" and not col.endswith("_sasa"):
                    plddt_cols.append(col)
                elif col.endswith("_sasa"):
                    other_cols.append((col, "Solv Access"))
                elif col.endswith("_hydro"):
                    other_cols.append((col, "Hydrophobic exposure"))
                else:
                    other_cols.append((col, col))
            # same labels as the plot legend (utils.results.track_display_names)
            names = meta.get("track_names", {})
            for col in blast_cols + plddt_cols:
                choices[col] = names.get(col, col)
            for col, fallback in other_cols:
                choices[col] = names.get(col, fallback)
        if range_df is not None and not range_df.empty:
            # one Color-by entry per annotation group with data, labelled from the registry
            for track in ("__domains__", "__sites__", "__mutations__"):
                scheme_sources, scheme_mut = _ANNOTATION_SCHEMES[track]
                if not _select_rows(range_df, scheme_sources, scheme_mut).empty:
                    choices[track] = group_label(track.strip("_"))
            topology_sources = sorted(set(range_df["source"]) & set(TOPOLOGY_SOURCES))
            if topology_sources:
                choices["__topology__"] = group_label("topology")
            if not range_df[range_df["source"] == "hydrophobic_patch"].empty:
                choices["__hydrophobic_patch__"] = "Hydrophobic patches"
            if not range_df[range_df["source"] == "secondary_structure"].empty:
                choices["__secondary_structure__"] = "Secondary structure"
        if iso_result and len(iso_result.get("isoforms", [])) > 1:
            choices["__isoforms__"] = "Isoforms"
        # NOTE: deliberately not calling site_scores() here — this effect (via _do_load)
        # is what sets aa_data/range_data/run_meta/iso_data/reagents_data, which
        # site_scores() depends on; reading it from the same execution that just wrote
        # those values made this effect a dependent of its own writes, causing an
        # infinite invalidate/rerun loop. seq_len > 0 is exactly score_tag_sites'
        # condition for producing a non-empty frame (see utils.scoring.score_tag_sites).
        if meta.get("seq_len", 0) > 0:
            choices["__score__"] = "Score"
        choices["__gray__"] = "None"
        color_by_choices.set(choices)
        ui.update_select("color_by", choices=choices, selected="(none)")

        await _send_plot(aa_df, range_df, meta, run_display_title(json_content),
                         _stamp_keys(iso_result) if iso_result else iso_result)
        _plot_epoch[0] += 1  # marks the full payload just sent above as current
        # always reset structure colors on load — don't rely on color_by reactive firing
        # (it won't fire if color_by was already "(none)" before this load)
        jet_colors = residue_colors_jet(meta.get("seq_len", 0))
        await session.send_custom_message("tagsites_set_colors",
                                          {"colors": jet_colors, "legend": {"type": "rainbow"}})
        if meta.get("pdb_path"):
            await _send_struct(meta["pdb_path"])
        else:
            # no AFDB structure for this run — clear out any structure left over
            # from a previously loaded run rather than leaving it stale on screen
            await session.send_custom_message("tagsites_clear_struct", {})
        # record the canonical on-disk path so _save_sites can write back
        wd = json_content["global"].get("working_dir", "")
        rn_str = json_content["global"].get("run_name", "")
        canon = os.path.join(wd, rn_str + ".run.json") if wd and rn_str else None
        json_path.set(canon)

        # restore the saved site selection; the batch app instead recomputes suggestions
        # (see _auto_suggest) unless the batch keeps this protein's sites (accepted)
        if auto_suggest:
            kept = kept_sites(canon) if kept_sites is not None and canon else None
            saved = list(kept or [])
        else:
            saved = json_content["global"].get("selected_sites", [])
        shared_sites.set(sorted(int(s) for s in saved))
        # only the batch app commits suggestions on load. The single app shows them as outlined
        # markers and commits nothing: a committed site is a decision, and the scoring basis is
        # not settled at load time anyway, since a proteome_db run writes its run JSON at once
        # and exports reagents on a background thread. Scoring without the reagent frame has no
        # near_guide or not_near_splice, so the regions it finds are not the ones the finished
        # run shows, and the stale picks used to sit frozen beside the live outlines
        _suggest_pending.set(bool(auto_suggest and not saved))
        if loaded_path is not None:
            loaded_path.set(canon)

    @reactive.effect
    @reactive.event(input.json_file_input)
    def load_results():
        """Propagate a Results-tab JSON upload to shared state.

        Validates the file first, then sets shared_json so that auto_load_results
        (and the Progress / Reagents tabs) all react to the same path — same path
        as when JSON is loaded through any other tab.
        """
        info = input.json_file_input()
        if not info:
            return
        path = info[0]["datapath"]
        # bundle ZIPs are valid — the interceptor in server.py handles extraction
        from utils.bundle import validate_run_json
        error = validate_run_json(path)
        if error:
            ui.notification_show(error, type="error", duration=8)
            return
        shared_json.set(path)

    @reactive.effect
    async def auto_load_results():
        """Auto-plot results whenever the JSON path changes or a run completes."""
        path = shared_json.get()
        # take a dependency on the completion trigger so we reload after tasks finish
        # even when the JSON path hasn't changed
        if shared_results_trigger is not None:
            shared_results_trigger.get()
        if not path:
            return
        try:
            with open(path) as f:
                json_content = json.load(f)
        except (FileNotFoundError, json.JSONDecodeError, UnicodeDecodeError):
            return
        await _do_load(json_content)

    @reactive.effect
    def _save_sites():
        """Write selected_sites back to the run JSON whenever they change."""
        sites = shared_sites.get()
        path  = json_path.get()
        if not path or not os.path.exists(path):
            return
        try:
            with open(path) as f:
                j = json.load(f)
            j.setdefault("global", {})["selected_sites"] = sites
            with open(path, "w") as f:
                json.dump(j, f, indent=2)
        except Exception:
            pass

    def _input_names():
        """Build the dict of namespaced Shiny input IDs to send to JS."""
        return {
            "residue_click": session.ns("residue_click"),
            "struct_click":  session.ns("struct_click"),
            "remove_site":   session.ns("remove_site"),
            "iso_hide":      session.ns("iso_hide"),
        }

    def _score_payload(scores, cfg, seq_len):
        """Build the score* payload keys shared by the full plot and incremental rescore.

        `cfg` must be the merged config that produced `scores` (base criteria plus any
        synthesized user-restriction ones) or mask_reasons() will silently drop the
        user-restriction tooltip labels.
        """
        if scores is None or scores.empty or not seq_len:
            return {"scoreTrack": [], "scoreFlags": [], "scoreMasked": [],
                    "scoreMaskReasons": [], "scoreMax": 1, "suggestedSites": [],
                    "suggestedRegions": []}
        regions = _suggest_regions(scores)
        # the batch app records these so a reagent name can carry its site's rank. The run
        # path travels with the ranks: a protein switch updates sites and ranks through
        # different reactives, so an unkeyed dict can hand the next protein these ranks
        if shared_regions is not None:
            with reactive.isolate():
                path = json_path.get()
            shared_regions.set({"path": path,
                                "ranks": {int(r["pos"]): r["label"] for r in regions}})
        by_pos = scores["score"]
        flags_by_pos = dict(zip(scores.index, failed_flags(scores, cfg)))
        masked_by_pos = scores["masked"]
        mask_reasons_by_pos = dict(zip(scores.index, mask_reasons(scores, cfg)))
        return {
            "scoreTrack": [int(by_pos[p]) if p in by_pos.index else None
                          for p in range(1, seq_len + 1)],
            "scoreFlags": [flags_by_pos.get(p, []) for p in range(1, seq_len + 1)],
            "scoreMasked": [bool(masked_by_pos[p]) if p in masked_by_pos.index else False
                           for p in range(1, seq_len + 1)],
            "scoreMaskReasons": [mask_reasons_by_pos.get(p, []) for p in range(1, seq_len + 1)],
            "scoreMax": max(1, int(score_max(cfg))),
            "suggestedSites": [r["pos"] for r in regions],
            # the score-equivalent span each site was chosen from, drawn behind its marker
            "suggestedRegions": [[r["start"], r["stop"]] for r in regions],
            # the offered termini, so their markers read as an end rather than a region
            "terminusSites": {r["label"][0]: r["pos"] for r in regions
                              if r["label"].endswith("term")},
        }

    async def _send_plot(aa_df, range_df, meta, title, iso_result=None):
        """Build and send all plot data to the native canvas renderer.

        Called from _do_load, so site_scores() is read under reactive.isolate(): it depends
        (via user_filter_spec) on the Advanced/Rescoring checkboxes that _do_load
        (re)renders, and a plain read would make the load effect a listener of its own
        dynamically-recreated inputs and loop forever. Using site_scores() rather than the
        bare config keeps the plot's suggestions identical to the auto-selected sites when
        restrictions apply from the start (the batch app's Setup site filters). See
        _push_rescore for the incremental path on later edits.
        """
        payload = build_plot_payload(aa_df, range_df, iso_result=iso_result, title=title,
                                     track_names=meta.get("track_names"),
                                     source_versions=meta.get("source_versions"))
        payload["seq"] = meta.get("query_seq", "")
        payload["inputs"] = _input_names()

        # tag-site score heatmap row (see utils/scoring.py, issue #32)
        with reactive.isolate():
            scores, cfg = site_scores()
        payload.update(_score_payload(scores, cfg, meta.get("seq_len", 0)))

        await session.send_custom_message("tagsites_set_plot", payload)

    _last_full_plot_epoch = {"v": None}

    @reactive.effect
    async def _push_rescore():
        """Push an incremental score/isoform-pane update when the advanced controls change.

        Skips the first invalidation after each _do_load — that rescore was already
        covered by the full tagsites_set_plot send — so only later advanced-panel edits
        trigger this (issue: don't wipe zoom/committed sites with a full plot re-send).
        """
        scores, cfg = site_scores()
        epoch = _plot_epoch[0]  # plain read, not reactive — see _plot_epoch's definition
        if _last_full_plot_epoch["v"] != epoch:
            _last_full_plot_epoch["v"] = epoch
            return
        meta = run_meta.get() or {}
        payload = _score_payload(scores, cfg, meta.get("seq_len", 0))
        payload["isoformPane"] = _build_isoform_pane(_visible_iso_result(), range_data.get())
        await session.send_custom_message("tagsites_set_scores", payload)

    async def _send_struct(pdb_path):
        """Read PDB file and send to 3Dmol viewer; clears the viewer if unreadable."""
        try:
            with open(pdb_path) as f:
                pdb_str = f.read()
        except OSError:
            await session.send_custom_message("tagsites_clear_struct", {})
            return
        await session.send_custom_message("tagsites_init_struct", {
            "pdb": pdb_str,
            "inputs": _input_names(),
        })

    # ── Click/selection handlers ─────────────────────────────────────────────────

    def _click_pos(raw):
        """Unwrap a [pos] click payload; JS wraps positions in a fresh array each
        click so re-clicking the same residue still invalidates server-side
        (py-shiny skips updates when the new value `is` the cached small int).
        """
        if raw is None:
            return None
        if isinstance(raw, (list, tuple)):
            raw = raw[0]
        return int(raw)

    @reactive.effect
    @reactive.event(input.residue_click)
    def on_residue_click():
        """Add a residue to the committed (green) site list."""
        pos = _click_pos(input.residue_click())
        if pos is None:
            return
        sites = sorted(set(shared_sites.get()) | {pos})
        shared_sites.set(sites)

    @reactive.effect
    @reactive.event(input.struct_click)
    def on_struct_click():
        """Add a residue to the committed (green) site list from a 3D structure click."""
        pos = _click_pos(input.struct_click())
        if pos is None:
            return
        sites = sorted(set(shared_sites.get()) | {pos})
        shared_sites.set(sites)

    @reactive.effect
    @reactive.event(input.add_nterm_button)
    def on_add_nterm():
        """Add position 1 (N-terminus), or warn first if its tier calls for it."""
        if not input.add_nterm_button():
            return
        _try_add_terminus("N")

    @reactive.effect
    @reactive.event(input.add_cterm_button)
    def on_add_cterm():
        """Add the last residue (C-terminus), or warn first if its tier calls for it."""
        if not input.add_cterm_button():
            return
        _try_add_terminus("C")

    @reactive.effect
    @reactive.event(input.add_suggested_button)
    def on_add_suggested():
        """Add the top-scoring, well-spaced tag sites (see utils.scoring.score_tag_sites)."""
        scores, _ = site_scores()
        picked = _suggest(scores) if scores is not None and not scores.empty else []
        if not picked:
            return
        sites = sorted(set(shared_sites.get()) | set(picked))
        shared_sites.set(sites)

    @reactive.effect
    def _auto_suggest():
        """Select the suggested sites once per load of a run with none saved (batch app).

        Runs as its own effect, not inside _do_load: site_scores() depends on the values
        _do_load writes, so reading it there would loop (see the note in _do_load).
        """
        if not _suggest_pending.get():
            return
        scores, _ = site_scores()
        with reactive.isolate():
            _suggest_pending.set(False)
            picked = _suggest(scores) if scores is not None and not scores.empty else []
            if picked:
                shared_sites.set(sorted(set(picked)))

    @reactive.effect
    @reactive.event(input.clear_highlights_button)
    def on_clear():
        """Clear all committed tag sites."""
        shared_sites.set([])
        for _armed in _term_armed.values():
            _armed.set(None)

    @reactive.effect
    @reactive.event(input.remove_site)
    def on_remove_site():
        """Remove a committed site via its chip × button."""
        pos = input.remove_site()
        if pos is None:
            return
        pos = int(pos)
        sites = [s for s in shared_sites.get() if s != pos]
        shared_sites.set(sites)

    @reactive.effect
    @reactive.event(input.iso_hide)
    def on_iso_hide():
        """Hide an isoform (double-click in the pane) by unchecking its Show box."""
        key = input.iso_hide()
        if not key:
            return
        for i, iso in enumerate((iso_data.get() or {}).get("isoforms", [])):
            if isoform_key(iso, i) == key and not iso.get("is_query"):
                ui.update_checkbox(f"iso_show_{_safe_id(key)}", value=False)

    @reactive.effect
    @reactive.event(input.iso_show_all)
    def on_iso_show_all():
        """Re-check every isoform's Show box."""
        for i, iso in enumerate((iso_data.get() or {}).get("isoforms", [])):
            ui.update_checkbox(f"iso_show_{_safe_id(isoform_key(iso, i))}", value=True)

    # ── Sync JS highlight state whenever Python state changes ───────────────────

    @reactive.effect
    async def sync_js_states():
        """Push committed state to both JS surfaces."""
        await session.send_custom_message("tagsites_set_states", {
            "committed": sorted(shared_sites.get()),
        })

    # ── Color-by handler ─────────────────────────────────────────────────────────

    @reactive.effect
    async def sync_js_colors():
        """Compute per-residue colors for the selected track and send to 3D viewer.

        Not gated with @reactive.event(input.color_by) — the __score__ branch below reads
        site_scores(), so a live rescore (advanced-panel change) also refreshes the
        structure coloring, not just an explicit color_by change.
        """
        track = input.color_by()
        if not track or track == "(none)":
            meta = run_meta.get()
            seq_len = meta.get("seq_len", 0) if meta else 0
            colors = residue_colors_jet(seq_len) if seq_len else []
            await session.send_custom_message("tagsites_set_colors",
                                              {"colors": colors,
                                               "legend": {"type": "rainbow"}})
            return

        if track == "__gray__":
            meta = run_meta.get()
            seq_len = meta.get("seq_len", 0) if meta else 0
            await session.send_custom_message("tagsites_set_colors",
                                              {"colors": ["#d9d9d9"] * seq_len, "legend": None})
            return

        if track == "__score__":
            scores, _ = site_scores()
            meta = run_meta.get()
            seq_len = meta.get("seq_len", 0) if meta else 0
            vmax = max(1, int(scores["score"].max())) if scores is not None and not scores.empty else 1
            colors = []
            if scores is not None and not scores.empty and seq_len:
                by_pos = scores["score"]
                masked_by_pos = scores["masked"]
                for p in range(1, seq_len + 1):
                    if p not in by_pos.index:
                        colors.append("#e8e8e8")
                    elif masked_by_pos[p]:
                        colors.append(_MASKED_HEX)
                    else:
                        colors.append(score_cmap_hex(by_pos[p] / vmax))
            legend = {"type": "gradient", "cmap": "viridis", "label": "Score",
                     "vmin": 0, "vmax": vmax, "maskedColor": _MASKED_HEX, "maskedLabel": "masked"}
            await session.send_custom_message("tagsites_set_colors",
                                              {"colors": colors, "legend": legend})
            return

        task_name, scheme = track.rsplit(":", 1) if ":" in track else (track, "categorical")
        meta = run_meta.get()
        seq_len = meta.get("seq_len", 0) if meta else 0
        hex_color = task_colors.get().get(task_name, "#888888")

        colors, legend = _build_colors_and_legend(
            track, task_name, scheme,
            aa_data.get(), range_data.get(), seq_len, hex_color,
            iso_result=_visible_iso_result(),
            track_names=(meta or {}).get("track_names"),
        )
        if colors is None:
            return

        # the Sites scheme also shows sidechains for the (short) site residues
        sticks = []
        if track in ("__sites__", "__mutations__"):
            sticks = residues_for_sidechains(range_data.get(), seq_len,
                                             *_ANNOTATION_SCHEMES[track])
        await session.send_custom_message("tagsites_set_colors",
                                          {"colors": colors, "legend": legend, "sticks": sticks})

    # ── Outputs ──────────────────────────────────────────────────────────────────

    @render.ui
    def json_upload_card():
        """Render the JSON upload card; collapsed and warning-free when data is loaded."""
        return _json_upload_card(
            "json_file_input", "ts-json-body", "Upload results JSON/ZIP",
            run_name.get() is not None,
        )

    @render.ui
    def color_buttons_ui():
        """Render color-by buttons above the structure viewer."""
        choices = color_by_choices.get()
        if not choices:
            return ui.div()
        color_by_input_id = session.ns("color_by")
        _isoforms_tooltip = (
            "Isoform coverage from UniProt annotation where available, otherwise inferred from "
            "same-organism BLAST hits. Segments reflect protein sequence coverage, not genomic "
            "exon boundaries."
        )
        buttons = [
            ui.tags.button(
                label,
                onclick=f"tsSetColorBy(this, '{val}', '{color_by_input_id}')",
                class_="btn btn-sm ts-colorby-btn" + (" ts-colorby-active" if val == "(none)" else ""),
                title=_isoforms_tooltip if val == "__isoforms__" else None,
            )
            for val, label in choices.items()
        ]
        reset_btn = ui.tags.button(
            "↻ Reset", onclick="tsResetStructureView()",
            title="Reset the structure to its default orientation and zoom",
            class_="btn btn-sm ts-mode-btn",
        )
        png_btn = ui.tags.button(
            "⬇ PNG", onclick="tsDownloadStructurePng()",
            title="Download the current structure view as PNG",
            class_="btn btn-sm ts-colorby-btn",
        )
        return ui.div(*buttons, ui.span("|", class_="ts-divider"), reset_btn, png_btn,
                      class_="ts-colorby-row")

    @render.ui
    def terminus_verdict():
        """Compact 'N M1 · ok / C K742 · masked (reason)' readout, plus the button styling.

        The style block is emitted here rather than re-rendering the two buttons: replacing an
        input_action_button's DOM rebinds it and resets its click count to 0, which would break
        the confirm-twice logic. Only a <style> element is swapped, so the buttons are untouched.
        """
        info = terminus_info()
        meta = run_meta.get() or {}
        seq = meta.get("query_seq", "")
        if not meta.get("seq_len"):
            return ui.div()
        spans, css = [], []
        for end in ("N", "C"):
            v = info.get(end) or {}
            pos = v.get("pos", 0)
            aa = seq[pos - 1] if seq and 0 < pos <= len(seq) else "?"
            armed = _term_armed[end].get() is not None
            text = f"{end} {aa}{pos} · {v.get('tier', 'ok')}"
            if v.get("reasons"):
                text += " (" + "; ".join(v["reasons"][:2]) + ")"
            # reagent quality, not biology, so it is kept out of the tier and its reasons
            if not v.get("warns") and not v.get("guide_near", True):
                text += " · no guide within {} bp".format(v.get("guide_bp"))
            if armed:
                text += " — click again to confirm"
            spans.append(ui.span(text, class_=f"ts-term-verdict ts-term-{v.get('tier', 'ok')}",
                                 title="; ".join(v.get("reasons") or [])))
            # muted while flagged, amber once armed; a putative terminus that does not warn
            # still gets an amber outline, visible but in no way blocking. Addressed by id so
            # the button's own DOM (and its click counter) is never replaced
            btn = session.ns(f"add_{end.lower()}term_button")
            if v.get("warns"):
                css.append("#{} {{ background:{}; border-color:{}; color:#6c757d; }}".format(
                    btn, "#fff3cd" if armed else "#f3f3f3", "#e0a800" if armed else "#b9b9b9"))
            elif v.get("tier") == "putative":
                css.append("#{} {{ border-color:#e0a800; color:#997404; }}".format(btn))
        return ui.div(ui.tags.style("\n".join(css)), *spans, class_="ts-term-row")

    @render.ui
    def chosen_sites_display():
        """Render chosen-site chips with × remove buttons."""
        sites = shared_sites.get()
        if not sites:
            return ui.div(
                ui.span("No sites chosen yet — click residues in the plot or structure to select.",
                        class_="ts-empty-hint"),
                id="ts-sites-box",
            )
        meta = run_meta.get() or {}
        seq = meta.get("query_seq", "")
        remove_id = session.ns("remove_site")
        chips = []
        for pos in sites:
            aa = seq[pos - 1] if seq and 0 < pos <= len(seq) else "?"
            label = f"{aa}{pos}"
            chip = ui.span(
                label,
                ui.tags.button(
                    "×",
                    class_="ts-chip-remove",
                    onclick=f"tsRemoveSite({pos}, '{remove_id}')",
                    title=f"Remove {label}",
                ),
                class_="ts-site-chip",
            )
            chips.append(chip)
        return ui.div(*chips, id="ts-sites-box")

    @render.ui
    def advanced_panel():
        """Advanced / Rescoring accordion — isoform + topology tag restrictions.

        Restricts scoring/suggested-sites/structure coloring only — never which sites get
        reagents designed (Reagents tab annotates isoform specificity instead; see
        modules/reagents_server.py). Hidden entirely when there's nothing to restrict.

        Deliberately depends only on iso_data/range_data (i.e. re-renders on a new run
        load), NOT on site_scores() — site_scores() itself depends on the checkboxes this
        function creates, so reading it here would re-render the checkboxes every time
        their own value changes, which re-fires their "set" event and never settles. The
        live position count instead lives in the separate filter_summary output below.
        """
        iso_result = iso_data.get() or {}
        isoforms = sorted(iso_result.get("isoforms", []), key=lambda x: x.get("length", 0),
                          reverse=True)
        topology_labels = _topology_labels()
        if site_filters is not None:
            topology_labels = [lbl for lbl in topology_labels
                               if lbl not in _SIGNAL_LABELS | _TM_LABELS
                               | _INSIDE_LABELS | _OUTSIDE_LABELS]
        topology_sources_present = _topology_sources_present()
        if len(isoforms) <= 1 and not topology_labels and site_filters is None:
            return ui.div()

        body = []
        mask_body = []  # everything under the "Mask sites" header (after the isoform group)
        # batch app: the Setup site filters, switchable per protein
        if site_filters is not None:
            within = int(_filter_default("guide_within") or 0)
            switches = [
                ui.input_switch("filt_no_nterm", "Mask N-terminus (residue 1)",
                                value=bool(_filter_default("no_nterm"))),
                ui.input_switch("filt_no_cterm", "Mask C-terminus (last residue)",
                                value=bool(_filter_default("no_cterm"))),
            ]
            if within:
                switches.append(ui.input_switch(
                    "filt_guide_within", "Mask sites with no guide cut within {} bp".format(within),
                    value=True))
            for key, text in (("mask_signal", "Mask signal / transit peptides"),
                              ("mask_tm", "Mask transmembrane spans"),
                              ("mask_inside", "Mask inside (cytosolic)"),
                              ("mask_outside", "Mask outside (lumenal / extracellular)"),
                              ("mask_domain", "Mask domains (Pfam)"),
                              ("mask_uniprot", "Mask UniProt sites")):
                switches.append(ui.input_switch("filt_" + key, text,
                                                value=bool(_filter_default(key))))
            mask_body.append(ui.div(
                *switches,
                ui.span("Masks suggestions only; any site can still be added by hand.",
                        class_="ts-filter-hint"),
                class_="ts-site-filters"))

        if len(isoforms) > 1:
            # Show before Tag so Tag ends up the rightmost column in both matrices —
            # matches the Phobius matrix below (Name, Tag) at the same 340px width, so
            # the Tag checkboxes line up vertically between the two matrices.
            header = ui.div(
                ui.span("", class_="ts-matrix-name-label"),  # no group header; keeps the grid cell
                ui.span("Show", class_="ts-matrix-col-label"),
                ui.span("Tag", class_="ts-matrix-col-label"),
                class_="ts-iso-matrix-row ts-matrix-header",
            )
            iso_rows = []
            for i, iso in enumerate(isoforms):
                k = _safe_id(isoform_key(iso, i))
                # UniProt accession is the preferred row label — it's the stable,
                # unambiguous identifier; fall back to name/index for BLAST-inferred
                # isoforms that have no accession (see derive_isoforms.py)
                label = iso.get("accession") or iso.get("name") or f"isoform {i + 1}"
                length = iso.get("length")
                if length:
                    label += f" ({length} aa)"
                is_query = bool(iso.get("is_query"))
                # the query row's Show is a real (Bootstrap-styled) checkbox, same as the
                # other rows, just disabled client-side below — a raw unstyled <input>
                # looked visually different (no Bootstrap checkbox skin) from the rest
                show_class = "ts-query-show-cell" if is_query else ""
                iso_rows.append(ui.div(
                    ui.span(label + (" (query)" if is_query else ""), class_="ts-matrix-name"),
                    ui.div(ui.input_checkbox(f"iso_show_{k}", "", value=True, width="auto"),
                          class_=show_class),
                    ui.div(ui.input_checkbox(f"iso_tag_{k}", "", value=True, width="auto"),
                          class_="ts-iso-tag-cell"),
                    class_="ts-iso-matrix-row",
                ))
            body.append(ui.div(
                header, *iso_rows,
                id="ts-iso-matrix",
                class_="ts-matrix",
            ))
            body.append(ui.input_action_button("iso_show_all", "Show all isoforms",
                                               class_="btn-sm btn-outline-secondary"))
            body.append(ui.div(
                ui.input_switch("iso_constitutive_only", "Constitutive only",
                                value=bool(_filter_default("constitutive_only"))),
                ui.span("— overrides the Tag column above (disables those checkboxes); "
                        "restricts tagging to sequence present in every shown isoform.",
                        class_="ts-filter-hint"),
                class_="ts-constitutive-toggle",
            ))
            # purely client-side: disables the isoform matrix's Tag checkboxes while
            # Constitutive-only is on, and permanently disables the query row's Show
            # checkbox (it's always visible; the input is never read server-side).
            # Not done by re-rendering this output on the switch's value (see the
            # docstring above — that would recreate the switch itself and reset it,
            # since this whole function would become a dependent of its own
            # dynamically-created input).
            toggle_id = session.ns("iso_constitutive_only")
            body.append(ui.tags.script(ui.HTML(f"""
                (function() {{
                  var toggle = document.getElementById("{toggle_id}");
                  var tagBoxes = document.querySelectorAll("#ts-iso-matrix .ts-iso-tag-cell input[type=checkbox]");
                  function sync() {{
                    tagBoxes.forEach(function(cb) {{ cb.disabled = toggle.checked; }});
                  }}
                  if (toggle) {{ toggle.addEventListener("change", sync); sync(); }}
                  document.querySelectorAll("#ts-iso-matrix .ts-query-show-cell input[type=checkbox]")
                    .forEach(function(cb) {{ cb.disabled = true; cb.title = "The query isoform can't be hidden"; }});
                }})();
            """)))

        if topology_labels:
            topo_header = ui.div(
                ui.span(group_label("topology"), class_="ts-matrix-name-label"),
                ui.span("Tag", class_="ts-matrix-col-label"),
                class_="ts-topo-matrix-row ts-matrix-header",
            )
            topo_rows = [
                ui.div(
                    ui.span(lbl, class_="ts-matrix-name"),
                    ui.div(ui.input_checkbox(f"topology_tag_{_safe_id(lbl)}", "",
                                             value=_topology_default(lbl), width="auto")),
                    class_="ts-topo-matrix-row",
                )
                for lbl in topology_labels
            ]
            mask_body.append(ui.div(
                topo_header, *topo_rows,
                class_="ts-matrix",
            ))

        # second group: masks, set off from the isoform group by a separator and a header
        if mask_body:
            if body:
                body.append(ui.tags.hr(class_="ts-filter-divider"))
            body.append(ui.span("Mask sites", class_="ts-mask-header"))
            body.extend(mask_body)

        body.append(ui.output_text("filter_summary"))

        return ui.accordion(
            ui.accordion_panel("Rescoring (Advanced)", *body),
            open=False, id="advanced_accordion", class_="ts-advanced-accordion",
        )

    @render.text
    def filter_summary():
        """Live '412 / 854 positions available' line — separate from advanced_panel

        so a rescore updates the count without re-rendering (and re-triggering) the
        Show/Tag checkboxes themselves.
        """
        scores, _ = site_scores()
        meta = run_meta.get() or {}
        seq_len = meta.get("seq_len", 0)
        if scores is None or scores.empty or not seq_len:
            return ""
        available = int((~scores["masked"]).sum())
        return f"{available} / {seq_len} positions available"

    _aln_refresh = reactive.Value(0)   # bumped when a closed pane is opened
    _aln_embedded = [set()]            # panes whose PDF is in the last render

    @render.ui
    def alignments_container():
        """Render blast alignment PDFs as collapsible accordion panes."""
        alns = aln_meta.get()
        _aln_refresh.get()
        if not alns:
            return ui.div()

        # PDFs (up to ~1.5 MB each) are embedded only for open panes, so a load sends none
        try:
            with reactive.isolate():
                open_panes = set(input.ts_aln_accordion() or [])
        except Exception:
            open_panes = set()
        panels = []
        for aln_path, task_name, params in alns:
            pdf_path = aln_path.removesuffix(".aln") + ".pdf"

            param_rows = [
                ui.tags.tr(ui.tags.td(k), ui.tags.td(str(v)))
                for k, v in params.items()
            ]
            param_table = ui.tags.table(
                ui.tags.tbody(*param_rows),
                class_="ts-aln-params",
            ) if param_rows else ui.div()

            if os.path.exists(pdf_path) and task_name not in open_panes:
                body = ui.div(param_table, ui.p("Loading alignment…", class_="text-muted"))
            elif os.path.exists(pdf_path):
                with open(pdf_path, "rb") as f:
                    b64 = base64.b64encode(f.read()).decode("ascii")
                embed = ui.tags.iframe(
                    src=f"data:application/pdf;base64,{b64}",
                    style="width:100%; height:400px; border:none;",
                )
                body = ui.div(
                    param_table,
                    ui.div(embed, class_="ts-aln-svg-wrap"),
                )
            else:
                body = ui.div(
                    param_table,
                    ui.p(f"Alignment image not found: {os.path.basename(pdf_path)}",
                         style="color:#c00;"),
                )

            panels.append(ui.accordion_panel(task_name, body))

        if not panels:
            return ui.div()
        return ui.div(
            ui.h4("Alignments"),
            ui.accordion(*panels, id="ts_aln_accordion", open=sorted(open_panes) or False),
        )

    @reactive.effect
    @reactive.event(input.ts_aln_accordion)
    def _aln_pane_opened():
        """Re-render the alignments when a pane opens so its PDF gets embedded."""
        opened = set(input.ts_aln_accordion() or [])
        if opened - _aln_embedded[0]:
            _aln_embedded[0] = opened
            _aln_refresh.set(_aln_refresh.get() + 1)
        else:
            _aln_embedded[0] = opened
