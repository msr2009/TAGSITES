"""reagents_server.py — Shiny module server for the Design Reagents tab.

Loads the run JSON (via shared_json) and the precomputed .reagents.tsv, then
presents one accordion card per chosen tag site (shared_sites) with ASCII
diagrams, guide-RNA selection checkboxes, and output downloads.
"""

import json
import os
import re
import sys
from pathlib import Path

import pandas as pd
from shiny import module, reactive, render, ui

# ensure scripts/ is importable from the app context
sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))
from reagent_sequences import (
    annotate_region_spans,
    ascii_diagram,
    build_custom_pcr_primers,
    check_recut_risk,
    RESTORED_DESC,
    design_genotyping_primers,
    design_pcr_primers,
    phos_sides,
    strip_phos,
    truncate_arms,
    truncate_arms_with_tolerance,
)
from cds_check import format_mismatches, read_sidecar as read_model_check
from offtarget_remote import load_sidecar as load_offtarget_sidecar
from offtarget_screen import predict_amplicons
from plasmid_assembly import (
    OLIGO_MAX,
    SAPI_SITE,
    SAPI_RC,
    SAPTRAP_OVERHANGS,
    find_internal_sapi,
    sapi_amplification_primers,
)

import reagent_bundle as RB
from modules.json_card import json_upload_card as _json_upload_card
from modules.setup_server import _off_loop
from modules.setup_ui import label_with_tip
from utils.results import load_isoforms_from_json, load_run_metadata
from utils.tag_filters import position_isoform_labels, describe_position_isoforms

_TAGS = RB.load_tag_table()

# Arm-length defaults by repair type
_ARM_DEFAULTS = RB.ARM_DEFAULTS

# Shared by both amplicon tabs: the same choice, worded once. Which primer the
# phosphate lands on follows each site's cut geometry (reagent_sequences.phos_sides),
# so the label says "one primer" rather than naming a side.
_PHOS_LABEL = ("5′ phosphorylate one primer (for making single-stranded templates "
               "with lambda exonuclease)")

# Genotyping-primer design window: how far off the insert primers must sit
_GENOTYPING_FLANK_MIN = 50
_GENOTYPING_FLANK_MAX = 150
_GENOTYPING_MARGIN    = 60   # extra room beyond flank_max for primer3 to search

# Hover guidance for the RS3 badge/label. Deliberately states the bands, the typical
# range, and the two things the score is NOT, since a bare number invites over-reading.
_RS3_TIP = (
    "Rule Set 3 predicted Cas9 cutting efficiency (DeWeirdt et al. 2022). "
    "Higher is better: above +0.5 is strong, −0.5 to +0.5 is typical, below −0.5 is weak. "
    "Most NGG sites in a real locus score below 0, so a guide's rank among the region's "
    "candidates is usually more informative than the raw value."
)

# Hover guidance for the off-target badge. States plainly what the screen does and does
# not cover, so a low count is never read as a clean bill of health.
_OT_TIP = (
    "Two taxid-scoped BLAST screens against ENA: the whole genomic region (finding "
    "duplicated segments, e.g. paralogous gene families) and all spacers in one query "
    "(finding scattered near-matches). A site is counted only when its 3' end is intact and "
    "mismatches are within threshold; the guide's own on-target site and its gene's own "
    "transcript records are excluded, and one locus reported by several genome submissions "
    "is counted once. \"identical\" means a perfect second copy — the guide will cut both. "
    "Many scattered hits cannot have their PAM confirmed, because BLAST often does not "
    "extend a short query that far; those are reported as unverified rather than assumed. "
    "This is a BLAST screen, not exhaustive mismatch enumeration with bulges as CRISPOR "
    "or Cas-OFFinder perform, so a count of 0 means \"nothing found\", not \"none exist\"."
)


def _safe_id(s):
    """Strip non-alphanumeric characters for use in a Shiny input ID."""
    return re.sub(r'[^A-Za-z0-9]', '_', str(s))


# ── module server ──────────────────────────────────────────────────────────────

@module.server
def reagents_server(input, output, session, shared_json, shared_sites):

    # ── reactive state ────────────────────────────────────────────────────────
    run_name         = reactive.Value(None)   # str or None
    working_dir      = reactive.Value("")
    stored_arm_len   = reactive.Value(1000)   # arm_length used when TSV was generated
    model_check      = reactive.Value(None)   # gene-model vs input-protein check (cds_check.py)
    reagents_df      = reactive.Value(None)   # full TSV as DataFrame or None
    selected_guides  = reactive.Value({})     # {residue_index (int): set(guide_id)}
    genotyping_results = reactive.Value({})   # {residue_index (int): {amplicon_type: {...}}}
    iso_labels_by_pos = reactive.Value({})    # residue_index -> [isoform label, ...]; see _load_json
    iso_all_labels    = reactive.Value([])    # every isoform label in the run, for constitutive detection

    # reactive path cell: drives _poll_for_tsv even when reagents_df stays None
    _tsv_path_cache = reactive.Value("")
    genomic_path    = reactive.Value("")   # region FASTA, for the GenBank records
    genewise_path   = reactive.Value("")   # Genewise output, for exon annotation

    # ── populate tag dropdown once at session start ───────────────────────────

    @reactive.effect
    def _init_tag_choices():
        """Populate the tag dropdown on session start; no reactive deps → runs once."""
        choices = {n: n for n in _TAGS} if _TAGS else {}
        choices["Custom"] = "Custom…"
        ui.update_select("tag_name", choices=choices,
                         selected=next(iter(_TAGS), "Custom"))

    # ── gene-model companions of the reagents TSV ─────────────────────────────

    _companion_args = {}   # reagent args / working_dir / run_name of the loaded run

    def _refresh_companions(reagent_args, tsv_path, wd, rn):
        """Point the model check, region FASTA and Genewise paths at the files beside the TSV.

        Called at load and again when the TSV appears, because a from-database run writes the
        gene-model files after the run JSON is first loaded.
        """
        _companion_args.update(reagent_args=reagent_args, tsv_path=tsv_path, wd=wd, rn=rn)
        # written beside the TSV by design_tag_reagents; None when the run predates the check
        model_check.set(
            read_model_check(str(Path(tsv_path).with_suffix("")) + ".model_check.json")
            if tsv_path else None
        )
        # the GenBank records span the whole genomic region, so keep the paths to
        # the region FASTA and the Genewise output the reagents were designed
        # against. The runner rewrites both to its own *_genewise.* files when it
        # runs Genewise itself, so prefer those and fall back to the run JSON's.
        gw_prefix = os.path.join(wd, rn + "_genewise") if wd and rn else ""
        cand_fa = [reagent_args.get("genomic_fasta", "")]
        cand_gw = [reagent_args.get("genewise", "")]
        if gw_prefix:
            cand_fa.insert(0, gw_prefix + ".genewise_genomic.fa")
            cand_gw.insert(0, gw_prefix + ".genewise.out.txt")
        genomic_path.set(next((p for p in cand_fa if p and os.path.exists(p)), ""))
        genewise_path.set(next((p for p in cand_gw if p and os.path.exists(p)), ""))

    # ── load run JSON whenever shared path changes ────────────────────────────

    @reactive.effect
    @reactive.event(shared_json)
    def _load_json():
        """Parse the run JSON and load the reagents TSV."""
        path = shared_json.get()
        if not path:
            return
        try:
            with open(path) as fh:
                j = json.load(fh)
        except Exception:
            return

        gb  = j.get("global", {})
        rn  = gb.get("run_name", "")
        wd  = gb.get("working_dir", "")
        run_name.set(rn if rn else None)
        working_dir.set(wd)

        # read reagent args to discover stored arm length and TSV path
        reagent_args = j.get("tasks", {}).get("REAGENTS_reagents", {}).get("args", {})
        s_arm = int(reagent_args.get("arm_length", 1000))
        stored_arm_len.set(s_arm)

        tsv_path = reagent_args.get("output", "")
        _tsv_path_cache.set(tsv_path)   # reactive set so _poll_for_tsv re-fires
        _refresh_companions(reagent_args, tsv_path, wd, rn)
        if tsv_path and os.path.exists(tsv_path):
            df = pd.read_csv(tsv_path, sep='\t')
            df["guide_id"] = (
                df["guide_strand"].astype(str)
                + "_" + df["pam_fwd_start"].astype(str)
                + "_" + df["spacer"].astype(str)
            )
            # stored arm length = minimum arm in the TSV (some sites may be shorter
            # than the requested arm_length when near sequence boundaries)
            try:
                actual_arm = int(min(
                    df["left_arm"].str.len().min(),
                    df["right_arm"].str.len().min(),
                ))
                stored_arm_len.set(actual_arm)
            except Exception:
                stored_arm_len.set(s_arm)
            reagents_df.set(df)
        else:
            reagents_df.set(None)

        # restore previously saved site selection if present
        saved_sites = gb.get("selected_sites", [])
        if saved_sites:
            shared_sites.set(sorted(int(s) for s in saved_sites))

        selected_guides.set({})

        # isoform specificity annotation (never filters which sites get reagents designed —
        # see utils/tag_filters.py; a user reviewing isoforms one at a time still gets
        # reagents for every site they collect across all of them)
        iso_result = load_isoforms_from_json(j)
        isoforms = iso_result.get("isoforms", []) if iso_result else []
        if len(isoforms) > 1:
            seq_len = load_run_metadata(j).get("seq_len", 0)
            iso_labels_by_pos.set(position_isoform_labels(isoforms, seq_len))
            iso_all_labels.set([iso.get("name") or iso.get("accession") or "" for iso in isoforms])
        else:
            iso_labels_by_pos.set({})
            iso_all_labels.set([])

    # ── poll for reagents TSV when it wasn't ready at load time ─────────────

    @reactive.effect
    def _poll_for_tsv():
        """Retry loading the reagents TSV every 2 s until it appears on disk.

        Fires when reagents_df is None (TSV missing at load time) and we have a
        known path.  Stops automatically once the file is found and loaded.
        """
        if reagents_df.get() is not None:
            return
        path = _tsv_path_cache.get()
        if not path:
            return
        reactive.invalidate_later(2.0)   # schedule next check before file test
        if not os.path.exists(path):
            return
        try:
            df = pd.read_csv(path, sep='\t')
            df["guide_id"] = (
                df["guide_strand"].astype(str)
                + "_" + df["pam_fwd_start"].astype(str)
                + "_" + df["spacer"].astype(str)
            )
            try:
                actual_arm = int(min(
                    df["left_arm"].str.len().min(),
                    df["right_arm"].str.len().min(),
                ))
                stored_arm_len.set(actual_arm)
            except Exception:
                pass
            reagents_df.set(df)
            if _companion_args:
                _refresh_companions(_companion_args["reagent_args"], path,
                                    _companion_args["wd"], _companion_args["rn"])
        except Exception:
            pass

    # ── upload from the reagents tab itself ───────────────────────────────────

    @reactive.effect
    @reactive.event(input.reagents_json_file)
    def _handle_upload():
        """Validate and push an uploaded JSON path into shared state."""
        info = input.reagents_json_file()
        if not info:
            return
        path = info[0]["datapath"]
        from utils.bundle import validate_run_json
        error = validate_run_json(path)
        if error:
            ui.notification_show(error, type="error", duration=8)
            return
        shared_json.set(path)

    # ── update arm-length default when repair type changes ────────────────────

    @reactive.effect
    def _arm_length_default():
        """Set a sensible default arm length for the chosen repair type."""
        repair = input.repair_type()
        default = _ARM_DEFAULTS.get(repair, 500)
        ui.update_numeric("arm_length", value=default)

    # ── filtered per-site dataframe ───────────────────────────────────────────

    @reactive.calc
    def sites_df():
        """DataFrame rows for the currently chosen tag sites only."""
        df    = reagents_df.get()
        sites = shared_sites.get()
        if df is None or not sites:
            return None
        mask = df["residue_index"].isin(sites)
        return df[mask].copy() if mask.any() else None

    # ── selection sync: scan per-guide checkboxes into selected_guides ─────────

    @reactive.effect
    def _sync_selection():
        """Collect checkbox states for every rendered guide into selected_guides."""
        df = sites_df()
        if df is None:
            return
        sel = {}
        for _, row in df.iterrows():
            rid = int(row["residue_index"])
            gid = str(row["guide_id"])
            cid = "sel_{}_{}".format(rid, _safe_id(gid))
            try:
                checked = input[cid]()
            except Exception:
                checked = False
            if checked:
                sel.setdefault(rid, set()).add(gid)
        selected_guides.set(sel)

    # ── insert sequence (from dropdown or custom text) ─────────────────────────

    @reactive.calc
    def _insert_seq():
        """Resolve the insert/tag DNA sequence from the dropdown or custom input."""
        name = input.tag_name() if hasattr(input, "tag_name") else "Custom"
        if name == "Custom":
            return input.tag_custom().strip().upper() if hasattr(input, "tag_custom") else ""
        return _TAGS.get(name, "").upper()

    # ── arm length validation ─────────────────────────────────────────────────

    def _effective_arm_len():
        """The arm length in force for the current repair type.

        Amplicon takes its arm length from its own Basic/Advanced tabs (the
        card's box is hidden for it); in Advanced the two primers can differ, so
        the longer governs what is truncated and written, and each oligo then
        takes its own. Every other repair type uses the card's box.
        """
        try:
            repair = input.repair_type()
        except Exception:
            repair = ""
        if repair == "amplicon":
            if _pcr_mode() == "advanced":
                try:
                    return max(int(input.pcr_fwd_arm()), int(input.pcr_rev_arm()))
                except Exception:
                    pass
            try:
                return int(input.pcr_arm())
            except Exception:
                pass
        return int(input.arm_length())

    @reactive.calc
    def _arm_ok():
        """True when the requested arm length <= stored arm length."""
        try:
            return _effective_arm_len() <= stored_arm_len.get()
        except Exception:
            return False

    def _wt_arms_for_row(row):
        """Return (wt_left, wt_right, wt_is_true) for a reagents row (reagent_bundle)."""
        return RB.wt_arms_for_row(row)

    @reactive.calc
    def _offtarget_sidecar():
        """Cached off-target BLAST hits written beside the reagents TSV, or None.

        The expensive BLAST ran once in the pipeline; reading its parsed HSPs back
        lets the genotyping primers designed on demand here be screened locally,
        with no further EBI submission.
        """
        tsv = _tsv_path_cache.get()
        if not tsv:
            return None
        return load_offtarget_sidecar(str(Path(tsv).with_suffix("")) + ".offtarget.json")

    def _offtarget_caveat(row):
        """One sentence stating what the off-target screen did or did not cover."""
        raw = row.get("offtarget_count", "")
        if raw is None or str(raw).strip() == "" or pd.isna(raw):
            return ("No off-target search ran for this site — \"not checked\" means exactly "
                    "that, not that a guide is clean; screen candidates externally "
                    "(e.g. CRISPOR) before ordering.")
        return ("Off-targets were screened by BLAST against this species, covering "
                "duplicated segments and scattered near-matches with their own PAM. That is "
                "a screen, not exhaustive enumeration with bulges, so confirm final "
                "candidates in CRISPOR before ordering.")

    def _rs3_display(row):
        """Return (badge_text, css_class, grid_value) for a guide's RS3 score, or None."""
        # Absent column = a TSV written before RS3 existed; render exactly as before
        if "rs3_score" not in row:
            return None
        raw = row["rs3_score"]
        if raw is None or str(raw).strip() == "" or pd.isna(raw):
            return ("RS3 —", "rs3-badge rs3-na", "— (not scored)")
        score = float(raw)
        # Fixed cutoffs (not percentile) so a band means the same thing across genes;
        # +/-0.5 is roughly half a standard deviation of RS3's z-scored training data
        band = "low" if score < -0.5 else ("medium" if score <= 0.5 else "high")
        pct = row.get("rs3_percentile", "")
        grid = "{:+.2f}".format(score)
        if pct is not None and str(pct).strip() != "" and not pd.isna(pct):
            grid += " ({:.0f}th pct of this region's candidates)".format(float(pct))
        return ("RS3 {:+.2f}".format(score), "rs3-badge rs3-{}".format(band), grid)

    def _offtarget_display(row):
        """Return (badge_text, css_class, grid_value) for a guide's off-target screen."""
        # A blank, "n/a" or 0 placeholder would read as "none found" and invite skipping
        # the external check, so an unscreened guide always says "not checked" outright.
        raw = row.get("offtarget_count", "")
        if raw is None or str(raw).strip() == "" or pd.isna(raw):
            status = str(row.get("offtarget_status", "") or "not_checked")
            why = {
                "failed":  "screen failed this run — screen externally (e.g. CRISPOR)",
                "pending": "screen still running at EBI",
            }.get(status, "not checked — needs a species; screen externally (e.g. CRISPOR)")
            return ("Off-target: not checked", "ot-badge ot-na", why)
        n = int(float(raw))
        detail = str(row.get("offtarget_detail", "") or "").strip()
        ident = row.get("offtarget_identical", "")
        has_identical = str(ident).strip() not in ("", "0") and not pd.isna(ident)
        # An identical second locus is the dangerous case: the guide cuts both copies,
        # so it is banded as a hit even though the count alone might look small
        band = "clean" if n == 0 else "hits"
        label = "Off-target: {}".format(n)
        if has_identical:
            label += " (identical)"
        return (label, "ot-badge ot-{}".format(band),
                detail or ("{} site{} found".format(n, "" if n == 1 else "s")))

    # ── pre-compute guide content (diagrams + truncated arms) ─────────────────

    @reactive.calc
    def _guide_content():
        """Truncate arms, build ASCII diagrams, and flag primer3 fallback use
        for all selected guides.

        Cached per (sites_df, arm_length, repair_type) — does not re-run on
        checkbox changes. Returns dict {guide_id: {left, right, diagram,
        used_fallback, custom_primers}} or {} on error. used_fallback reflects
        whichever primer-design path applies to the current repair_type
        (amplicon or SapTrap long-arm); False for repair types with no primer3
        step, including advanced amplicon mode, which designs nothing.
        custom_primers carries the supplied-primer oligos in that mode, since
        their per-side arms differ from the tab's single arm length; None
        otherwise.
        """
        df = sites_df()
        if df is None or not _arm_ok():
            return {}
        try:
            arm_len = _effective_arm_len()
        except Exception:
            return {}
        try:
            repair = input.repair_type()
        except Exception:
            repair = ""
        insert = _insert_seq()

        saptrap_long_arm = repair == "plasmid" and arm_len > OLIGO_MAX
        if saptrap_long_arm:
            try:
                tolerance = float(input.saptrap_arm_tolerance()) / 100.0
            except Exception:
                tolerance = 0.2
            try:
                saptrap_tm = float(input.saptrap_tm())
            except Exception:
                saptrap_tm = 60.0

        result = {}
        wt_extra = 10   # extra bp beyond arm_length shown in the WT row
        for _, row in df.iterrows():
            gid = str(row["guide_id"])
            used_fallback = False
            primer_tm = None   # Tm target (°C) of the primer-design path in use
            custom_primers = None   # advanced amplicon mode: the supplied-primer oligos
            try:
                wt_left_src, wt_right_src, wt_is_true = _wt_arms_for_row(row)

                # wt arms let truncate_arms extend an arm past arm_len when a
                # recut-blocking mutation sits farther out than the requested
                # length — otherwise it would get silently truncated away.
                left, right = truncate_arms(
                    str(row["left_arm"]), str(row["right_arm"]), arm_len,
                    left_arm_wt=wt_left_src if wt_is_true else None,
                    right_arm_wt=wt_right_src if wt_is_true else None,
                )
                # the WT display window must be at least as wide as the (possibly
                # mutation-extended) repair arm it's shown alongside, or the
                # diagram's column alignment breaks.
                left_wt  = wt_left_src[-max(arm_len + wt_extra, len(left)):]
                right_wt = wt_right_src[:max(arm_len + wt_extra, len(right))]
                diag = ascii_diagram(row, left, right,
                                     left_wt=left_wt, right_wt=right_wt,
                                     insert_seq=insert if repair == "ssodn" else None,
                                     wt_is_true=wt_is_true)

                if repair == "amplicon" and insert and _pcr_mode() == "advanced":
                    # the supplied primers are used as given; arms come off the
                    # stored arms so each side can exceed the tab's arm length
                    opts = _bundle_opts()
                    if opts["pcr_fwd_primer"] and opts["pcr_rev_primer"]:
                        phos_fwd, phos_rev = phos_sides(
                            int(row["cut_pos"]), int(row["insert_pos"]))
                        (_, fwd_seq), (_, rev_seq), custom_meta = build_custom_pcr_primers(
                            str(row["left_arm"]), str(row["right_arm"]),
                            opts["pcr_fwd_primer"], opts["pcr_rev_primer"],
                            opts["pcr_fwd_arm"], opts["pcr_rev_arm"],
                            opts["pcr_phos"] and phos_fwd, opts["pcr_phos"] and phos_rev,
                            left_arm_wt=wt_left_src if wt_is_true else None,
                            right_arm_wt=wt_right_src if wt_is_true else None,
                        )
                        custom_primers = {
                            "fwd": RB.prepend_ext(fwd_seq, opts["pcr_fwd_ext"]),
                            "rev": RB.prepend_ext(rev_seq, opts["pcr_rev_ext"]),
                            "fwd_arm": custom_meta["fwd_arm"],
                            "rev_arm": custom_meta["rev_arm"],
                            "arm_extended": custom_meta["arm_extended"],
                        }
                elif repair == "amplicon" and insert:
                    tm = 60.0
                    try:
                        tm = float(input.pcr_tm())
                    except Exception:
                        pass
                    phos = False
                    try:
                        phos = bool(input.pcr_phos())
                    except Exception:
                        pass
                    _, _, pcr_meta = design_pcr_primers(
                        left, right, insert, tm, phos,
                        int(row["cut_pos"]), int(row["insert_pos"]),
                    )
                    used_fallback = pcr_meta["used_fallback"]
                    primer_tm = tm
                elif saptrap_long_arm:
                    wleft, wright = truncate_arms_with_tolerance(
                        str(row["left_arm"]), str(row["right_arm"]), arm_len, tolerance,
                        left_arm_wt=wt_left_src if wt_is_true else None,
                        right_arm_wt=wt_right_src if wt_is_true else None,
                    )
                    left_oh5, right_oh5 = SAPTRAP_OVERHANGS["ha5"]
                    left_oh3, right_oh3 = SAPTRAP_OVERHANGS["ha3"]
                    _, _, meta5 = sapi_amplification_primers(
                        wleft, left_oh5, right_oh5, saptrap_tm,
                        nominal_length=arm_len, tolerance=tolerance, pinned_side='rev',
                    )
                    _, _, meta3 = sapi_amplification_primers(
                        wright, left_oh3, right_oh3, saptrap_tm,
                        nominal_length=arm_len, tolerance=tolerance, pinned_side='fwd',
                    )
                    used_fallback = meta5["used_fallback"] or meta3["used_fallback"]
                    primer_tm = saptrap_tm
            except Exception as e:
                left, right, diag = "", "", str(e)
            result[gid] = {
                "left": left, "right": right, "diagram": diag,
                "left_bp": len(left), "right_bp": len(right), "arm_len": arm_len,
                "used_fallback": used_fallback, "primer_tm": primer_tm,
                "custom_primers": custom_primers,
            }
        return result

    # ── recut risk: does the insert reconstitute the guide target? ────────────

    @reactive.calc
    def _recut_risk():
        """Dict {guide_id: bool} — True if the insert seq reconstitutes the guide target at the junction."""
        df = sites_df()
        insert = _insert_seq()
        content = _guide_content()
        if df is None or not insert or not content:
            return {}
        result = {}
        for _, row in df.iterrows():
            gid = str(row["guide_id"])
            c = content.get(gid, {})
            left = c.get("left", "")
            right = c.get("right", "")
            if not left or not right:
                result[gid] = False
                continue
            result[gid] = check_recut_risk(
                left, right, insert,
                str(row["spacer"]), str(row["pam_seq"]), str(row["guide_strand"])
            )
        return result

    # ── genotyping primer design (button-triggered) ────────────────────────────

    async def _screen_primers_locally(results, sidecar):
        """Swap duplicate-based amplicon predictions for the genome-wide local primer screen.

        Only when the run's screen was local (the sidecar says so). Any failure, such as
        BLAST+ missing on this machine, keeps the predictions already attached.
        """
        pairs = [{"id": "{}:{}".format(rid, kind), "fwd_seq": p["fwd_seq"], "rev_seq": p["rev_seq"]}
                 for rid, primers in results.items() for kind, p in primers.items()
                 if p.get("fwd_seq") and p.get("rev_seq")]
        if not pairs:
            return
        try:
            import offtarget_local
            from offtarget_screen import load_config

            # blocking subprocess work, so it runs off the event loop shared by every session
            screened = await _off_loop(
                offtarget_local.run_primer_screen, pairs, sidecar["_meta"]["taxid"],
                load_config(), self_spans=sidecar.get("self_spans") or {})
        except Exception:
            return
        for rid, primers in results.items():
            for kind, p in primers.items():
                hit = screened.get("{}:{}".format(rid, kind))
                if hit is not None:
                    p["offtarget_amplicons"] = hit["amplicons"]

    @reactive.effect
    @reactive.event(input.design_genotyping)
    async def _design_genotyping():
        """Design genotyping primers for every currently selected site.

        Site-level (not per-guide): genotyping primers flank the whole
        homology-arm region and don't depend on which guide is chosen. Uses the
        stored left_arm/right_arm from the reagents TSV (not the UI arm_length
        truncation) so there's enough flanking sequence for the design window.
        """
        df = sites_df()
        if df is None:
            ui.notification_show("No sites selected — choose sites in the Results tab first.",
                                 type="warning", duration=5)
            return
        insert = _insert_seq()
        if not insert:
            ui.notification_show("Enter or select an insert/tag sequence first.",
                                 type="warning", duration=5)
            return

        try:
            primer_opt_tm = float(input.primer_opt_tm())
        except Exception:
            primer_opt_tm = 60.0
        try:
            product_opt_size = int(input.product_opt_size())
        except Exception:
            product_opt_size = 200

        w = _GENOTYPING_FLANK_MAX + _GENOTYPING_MARGIN
        results = {}
        for rid in sorted(int(r) for r in df["residue_index"].unique()):
            row = df[df["residue_index"] == rid].iloc[0]
            left_arm  = str(row["left_arm"])
            right_arm = str(row["right_arm"])
            left_flank  = left_arm[-w:]  if len(left_arm)  >= w else left_arm
            right_flank = right_arm[:w] if len(right_arm) >= w else right_arm
            try:
                primers = design_genotyping_primers(
                    left_flank, right_flank, insert,
                    primer_opt_tm=primer_opt_tm,
                    product_opt_size=product_opt_size,
                    flank_min=_GENOTYPING_FLANK_MIN,
                    flank_max=_GENOTYPING_FLANK_MAX,
                )
            except Exception:
                primers = {}
            # Screen these primers against the cached BLAST hits. The arms are
            # PAM-mutated but coordinates are unaffected, and the left flank starts
            # at the same anchor the pipeline uses.
            sidecar = _offtarget_sidecar()
            if primers and sidecar:
                annotate_region_spans(primers, len(left_flank), len(insert),
                                      int(row["insert_pos"]) - len(left_flank))
                for p in primers.values():
                    if p.get("fwd_region_span") and p.get("rev_region_span"):
                        p["offtarget_amplicons"] = predict_amplicons(
                            sidecar.get("duplicates", []),
                            p["fwd_region_span"], p["rev_region_span"])
            results[rid] = primers

        sidecar = _offtarget_sidecar()
        if sidecar and (sidecar.get("_meta") or {}).get("backend") == "local":
            await _screen_primers_locally(results, sidecar)

        genotyping_results.set(results)
        n_ok = sum(1 for p in results.values() if p)
        ui.notification_show(
            "Designed genotyping primers for {}/{} site(s).".format(n_ok, len(results)),
            duration=5,
        )

    # ── Outputs ───────────────────────────────────────────────────────────────

    @render.ui
    def json_upload_card():
        """Collapsible JSON upload card."""
        return _json_upload_card(
            "reagents_json_file", "ts-reagents-json-body", "Upload run JSON",
            run_name.get() is not None,
        )

    @render.ui
    def run_header():
        """One-line run summary."""
        rn = run_name.get()
        if rn is None:
            return ui.span()
        df = reagents_df.get()
        n_sites = len(shared_sites.get())
        n_rows  = len(df) if df is not None else 0
        tsv_ok  = df is not None
        header = ui.div(
            ui.span("Run: "),
            ui.strong(rn),
            ui.span("  |  {}{} site(s) selected".format(
                n_sites, "  |  reagents TSV loaded ({} rows)".format(n_rows) if tsv_ok
                else "  |  ⚠ reagents TSV not found — run the Reagents task first"
            )),
            class_="run-header",
        )
        check = model_check.get()
        # which gene-model source won (gene_model.py): GenBank / UCSC / Genewise / GFF3
        source = (check or {}).get("source") or {}
        if source.get("note"):
            header = ui.div(header, ui.p("Gene model: " + source["note"], class_="ts-filter-hint"))
        if check and check.get("status") == "warn":
            notes = []
            if check.get("mismatches"):
                # numbering is right, but the genome codons differ from the protein
                notes.append(
                    "differs at {} residue(s) ({}); reagents are designed on the genomic codons, "
                    "site labels show your protein's residue".format(
                        len(check["mismatches"]), format_mismatches(check["mismatches"])))
            for d in check.get("deletions") or []:
                span = d["start"] if d["start"] == d["stop"] else "{}-{}".format(d["start"], d["stop"])
                notes.append("lacks your protein's residue(s) {}, so no reagents exist there".format(span))
            for i in check.get("insertions") or []:
                notes.append("has {} extra residue(s) after your residue {} (no sites listed for "
                             "them)".format(i["length"], i["after"]))
            return ui.div(header, ui.p(
                "⚠ Gene model {}. Residue numbers follow your protein. If this is unexpected, "
                "check the genomic region or upload a GenBank file with the correct "
                "CDS.".format("; ".join(notes)),
                class_="ts-warn"))
        return header

    @render.ui
    def tag_custom_area():
        """Conditional custom text area or sequence preview below the static tag select."""
        try:
            name = input.tag_name()
        except Exception:
            name = "Custom"
        if name == "Custom":
            return ui.input_text_area(
                "tag_custom", "Custom sequence (DNA, 5'→3', + strand)",
                value="", rows=2,
            )
        seq = _TAGS.get(name, "")
        if seq:
            return ui.p(
                "Sequence: ", ui.tags.code(seq[:60] + ("…" if len(seq) > 60 else "")),
                class_="section-hint",
            )
        return ui.span()

    @render.ui
    def genotyping_insert_warning():
        """Warn in the genotyping card only while no insert sequence is set."""
        if _insert_seq():
            return ui.span()
        return ui.div(
            "⚠ Set the insert sequence using the \"Tag / insert sequence\" "
            "dropdown above (select Custom to paste a sequence).",
            class_="ts-warn",
        )

    @render.ui
    def arm_length_box_style():
        """Hide the card's arm-length box for amplicon.

        Emitted as CSS rather than by re-rendering the input: an input_numeric
        rebuilt from @render.ui loses its current value, and every other repair
        type reads it. Keyed on the wrapper's class, not an id — Shiny namespaces
        only input/output ids, so a plain ui.div(id=...) inside a module renders
        the bare id and a session.ns() selector would never match it.
        """
        try:
            repair = input.repair_type()
        except Exception:
            repair = ""
        if repair != "amplicon":
            return ui.span()
        return ui.tags.style(".arm-length-box { display: none; }")

    @render.ui
    def repair_options():
        """Repair-type-specific options block rendered server-side."""
        repair = input.repair_type()

        if repair == "ssodn":
            return ui.div(
                ui.output_ui("ssodn_len_warning"),
            )

        if repair == "amplicon":
            tmpl = _insert_seq()
            children = []
            if not tmpl:
                children.append(ui.div(
                    "⚠ Set the insert sequence using the \"Tag / insert sequence\" "
                    "dropdown above — it's used as the PCR template.",
                    class_="ts-warn",
                ))
            # Basic and Advanced are tabs of one navset, so the selected tab is the
            # mode (input.pcr_mode) and switching tabs re-renders no inputs
            children.append(ui.div(ui.navset_tab(
                    ui.nav_panel(
                        "Basic",
                        ui.p("Both binding regions are designed from the template above.",
                             class_="section-hint"),
                        ui.input_numeric(
                            "pcr_arm",
                            label_with_tip(
                                "Homology arm length (bp)",
                                "Arm added to both primers, and the arm length written "
                                "to the homology-arm TSV. An arm is extended past this "
                                "length when a recut-blocking mutation sits farther out.",
                            ),
                            value=_ARM_DEFAULTS.get("amplicon", 35), min=10, max=2000,
                        ),
                        ui.input_numeric("pcr_tm", "Primer binding Tm target (°C)",
                                         value=60, min=40, max=80),
                        ui.div(
                            ui.input_checkbox("pcr_phos", _PHOS_LABEL, value=False),
                            class_="pcr-phos-row",
                        ),
                        value="basic",
                    ),
                    ui.nav_panel(
                        "Advanced",
                        ui.p("Each primer is used as given and its homology arm is sized "
                             "on its own, so two primers of different length can still be "
                             "ordered at one total length. Both are checked against the "
                             "template. The phosphate goes on whichever primer each "
                             "site's cut position calls for, as in Basic.",
                             class_="section-hint"),
                        ui.div(
                            ui.div("", class_="pcr-head"),
                            ui.div("Sequence (5′→3′)", class_="pcr-head"),
                            ui.div("Homology arm length", class_="pcr-head"),
                            *_pcr_primer_row("fwd", "Forward primer"),
                            *_pcr_primer_row("rev", "Reverse primer"),
                            class_="pcr-grid",
                        ),
                        ui.output_ui("pcr_binding_report"),
                        ui.div(
                            ui.input_checkbox("pcr_adv_phos", _PHOS_LABEL, value=False),
                            class_="pcr-phos-row",
                        ),
                        value="advanced",
                    ),
                    id="pcr_mode",
                    selected="basic",
            ), class_="pcr-tabs"))
            # Optional 5′ extensions, retired from the UI. The plumbing stays
            # live — _bundle_opts keeps pcr_fwd_ext/pcr_rev_ext at "" with the
            # inputs absent and reagent_bundle.prepend_ext is then a no-op — so
            # restoring the inputs is the only step needed to bring them back.
            # children += [
            #     ui.hr(style="margin: 0.5rem 0;"),
            #     ui.p("Optional 5′ extensions (e.g. Gibson assembly overhangs, "
            #          "restriction sites, SapI tails). Prepended to the arm overhang.",
            #          class_="section-hint"),
            #     ui.input_text("pcr_fwd_ext", "Forward primer 5′ extension", value="",
            #                   placeholder="e.g. AAACCCGGG"),
            #     ui.input_text("pcr_rev_ext", "Reverse primer 5′ extension", value="",
            #                   placeholder="e.g. TTTGGGCCC"),
            # ]
            return ui.div(*children)

        if repair == "plasmid":
            df = sites_df()
            children = []

            # ── arm-length mode hint ─────────────────────────────────────────
            try:
                arm_len = int(input.arm_length())
            except Exception:
                arm_len = None
            if arm_len is not None:
                if arm_len <= OLIGO_MAX:
                    mode_msg = (
                        "Arms ≤ {} bp → ordered as annealed oligo pairs (no PCR).".format(OLIGO_MAX)
                    )
                else:
                    mode_msg = (
                        "Arms {} bp > {} bp → PCR primers with SapI sites will be designed.".format(
                            arm_len, OLIGO_MAX)
                    )
                children.append(ui.p(mode_msg, class_="section-hint"))

            # ── Tm target + arm-length tolerance (shown only for PCR-arm mode) ─
            if arm_len is not None and arm_len > OLIGO_MAX:
                children.append(
                    ui.input_numeric("saptrap_tm", "Primer binding Tm target (°C)",
                                     value=60, min=40, max=80)
                )
                children.append(
                    ui.input_numeric(
                        "saptrap_arm_tolerance",
                        label_with_tip(
                            "Arm length tolerance (%)",
                            "Lets primer3 shrink or extend the far/outer end of the "
                            "arm within this percentage of the requested arm length, "
                            "to find a better-quality primer (Tm, hairpins, GC clamp). "
                            "The end at the insertion junction always stays exact.",
                        ),
                        value=20, min=0, max=50,
                    )
                )

            # ── optional GenBank output ──────────────────────────────────────
            children.append(
                ui.input_checkbox(
                    "saptrap_genbank",
                    "Generate ApE-compatible GenBank files",
                    value=False,
                )
            )

            return ui.div(*children)

        return ui.span()   # ha: no extra options

    def _pcr_primer_row(side, label):
        """One grid row for a supplied primer: label, sequence, arm + live total.

        Returned as a tuple of cells rather than a div, so the columns line up
        across both rows of the enclosing .pcr-grid. The column headers carry the
        names, so the inputs themselves are label-less. There is no per-primer
        phosphate cell: which primer carries it follows each site's own cut
        geometry, so it is one checkbox below the grid, not a column.
        """
        return (
            ui.div(label, class_="pcr-row-label"),
            ui.input_text(
                "pcr_{}_primer".format(side), None, value="",
                placeholder="anneals to the {} strand of the template".format(
                    "top" if side == "fwd" else "bottom"),
            ),
            ui.div(
                ui.input_numeric("pcr_{}_arm".format(side), None,
                                 value=_ARM_DEFAULTS.get("amplicon", 35),
                                 min=10, max=2000),
                ui.output_ui("pcr_{}_total".format(side), inline=True),
                class_="pcr-arm-cell",
            ),
        )

    def _pcr_total_text(side):
        """'<n> nt total' beside one primer's arm-length box (arm + binding sequence)."""
        opts = _bundle_opts()
        primer = strip_phos(opts["pcr_{}_primer".format(side)])
        arm = int(opts["pcr_{}_arm".format(side)] or 0)
        if not primer:
            return ui.span("{} bp arm".format(arm), class_="pcr-total")
        return ui.span("{} nt total".format(arm + len(primer)), class_="pcr-total")

    @render.ui
    def pcr_fwd_total():
        """Live total length beside the forward primer's arm-length box."""
        return _pcr_total_text("fwd")

    @render.ui
    def pcr_rev_total():
        """Live total length beside the reverse primer's arm-length box."""
        return _pcr_total_text("rev")

    @render.ui
    def pcr_binding_report():
        """Per-primer length arithmetic and template-binding verdict."""
        opts = _bundle_opts()
        insert = _insert_seq()
        if not (opts["pcr_fwd_primer"] or opts["pcr_rev_primer"]):
            return ui.div("Enter both primers to check them against the template.",
                          class_="section-hint")
        verdicts = RB.primer_verdicts(insert, opts) if insert else None
        rows = []
        for side, label in (("fwd", "Forward"), ("rev", "Reverse")):
            primer = strip_phos(opts["pcr_{}_primer".format(side)])
            if not primer:
                rows.append(ui.div("✖ {} primer: no sequence entered.".format(label),
                                   class_="ts-error"))
                continue
            if verdicts is None:
                continue
            verdict = verdicts[side]
            if not verdict["found"]:
                rows.append(ui.div("✖ {}: {}.".format(label, verdict["reason"]),
                                   class_="ts-error"))
                continue
            where = "binds template {}–{} ({} strand), {} mismatch{}, Tm {:.1f} °C".format(
                verdict["start"] + 1, verdict["end"], verdict["strand"],
                verdict["mismatches"], "" if verdict["mismatches"] == 1 else "es",
                verdict["tm"])
            rows.append(ui.div(
                "{} {}: {}.".format("✔" if verdict["acceptable"] else "✖", label, where),
                class_="section-hint" if verdict["acceptable"] else "ts-err"))
            if not verdict["acceptable"]:
                rows.append(ui.div("   {}.".format(verdict["reason"]), class_="ts-error"))
            if verdict["unmatched_5p"]:
                rows.append(ui.div(
                    "   {} nt 5′ tail not in the template (overhang).".format(
                        verdict["unmatched_5p"]), class_="section-hint"))
            if verdict["omitted_bases"]:
                rows.append(ui.div(
                    "⚠ {} primer binds {} nt inside the template — the amplicon omits "
                    "those tag bases.".format(label, verdict["omitted_bases"]),
                    class_="ts-warn"))
        if insert is None or not insert:
            rows.append(ui.div("⚠ No template to check against — set the insert sequence.",
                               class_="ts-warn"))
        return ui.div(*rows)

    @render.ui
    def ssodn_len_warning():
        """Warn if the total ssODN length exceeds the 200 nt IDT synthesis limit."""
        try:
            arm_len = int(input.arm_length())
            insert  = _insert_seq()
            total   = 2 * arm_len + len(insert)
        except Exception:
            return ui.span()
        if total > 200:
            return ui.div(
                "⚠ Estimated ssODN length is ~{} nt (limit ≈ 200 nt for IDT ultramer). "
                "Reduce arm length or use a shorter tag.".format(total),
                class_="ts-warn",
            )
        return ui.span()

    @render.ui
    def arm_length_warning():
        """Error shown next to the arm length input when it exceeds stored arm length."""
        if _arm_ok():
            return ui.span()
        try:
            arm_len = _effective_arm_len()
        except Exception:
            arm_len = "?"
        return ui.div(
            "⚠ Requested arm length ({} bp) exceeds the stored arm length "
            "({} bp). Use a smaller value or rerun the Reagents task with "
            "a larger arm_length.".format(arm_len, stored_arm_len.get()),
            class_="ts-error",
        )

    @render.ui
    def site_cards():
        """One accordion panel per chosen tag site."""
        sites = shared_sites.get()
        df    = sites_df()

        if not sites:
            return ui.div(
                ui.p("No tag sites selected yet. Go to the Results tab and "
                     "click residues to choose insertion sites.",
                     class_="section-hint"),
            )
        if df is None:
            return ui.div(
                ui.p("Reagents TSV not found. Run the Reagents task on the "
                     "Progress tab first.", class_="ts-error"),
            )

        content = _guide_content()   # cached; does not re-run on checkbox changes
        recut   = _recut_risk()

        panels = []
        for rid in sorted(sites):
            site_rows = df[df["residue_index"] == rid].copy()
            if site_rows.empty:
                continue
            aa = str(site_rows.iloc[0]["amino_acid"])
            # prefer the input protein's residue when the genomic codon differs from it
            check = model_check.get()
            subst = {m[0]: m for m in check["mismatches"]} if check else {}
            note = ""
            site_warning = None
            if rid in subst:
                _, prot_aa, genome_aa = subst[rid]
                aa = prot_aa
                note = " ⚠ (genome: {})".format(genome_aa)
                # the site is a protein/genome substitution: reagents follow the genome
                site_warning = ui.p(
                    "⚠ Your protein has {}{} but the genomic sequence encodes {} here. The "
                    "tag is inserted after the genomic codon, and the guides, homology arms "
                    "and recoding all use the genome sequence. Exported file names use the "
                    "genomic residue ({}{}).".format(prot_aa, rid, genome_aa, genome_aa, rid),
                    class_="ts-warn",
                )
            specificity = describe_position_isoforms(rid, iso_labels_by_pos.get(), iso_all_labels.get())
            site_label = (
                ui.span("{}{}{}".format(aa, rid, note),
                       ui.span(specificity, class_="iso-badge")) if specificity
                else "{}{}{}".format(aa, rid, note)
            )

            guide_divs = _build_guide_divs(site_rows, rid, content, recut)
            genotyping_div = _build_genotyping_div(
                genotyping_results.get().get(rid), len(_insert_seq()),
                RB.single_names(run_name.get() or 'run', _insert_tag_name())["arm"](
                    {"amino_acid": aa, "residue_index": rid}),
            )

            panels.append(
                ui.accordion_panel(
                    site_label,
                    site_warning,
                    genotyping_div,
                    *guide_divs,
                    value=str(rid),
                )
            )

        if not panels:
            return ui.div(ui.p("No reagent data for the chosen sites.", class_="section-hint"))

        return ui.accordion(
            *panels,
            multiple=True,
            open=False,
            class_="reagents-accordion",
            id="reagents_accordion",
        )

    @render.ui
    def download_row_top():
        """Download buttons above the site cards."""
        return _download_buttons("top")

    @render.ui
    def download_row_bottom():
        """Download buttons below the site cards."""
        return _download_buttons("bot")

    # ── download handlers ─────────────────────────────────────────────────────

    @render.download_button(
        filename=lambda: "{}_reagents.zip".format(run_name.get() or "reagents"))
    def download_sequences_top():
        """Download ZIP of all reagent files (top button)."""
        yield _build_zip()

    @render.download_button(
        filename=lambda: "{}_reagents.zip".format(run_name.get() or "reagents"))
    def download_sequences_bot():
        """Download ZIP of all reagent files (bottom button)."""
        yield _build_zip()

    # ── private helpers ───────────────────────────────────────────────────────

    def _arm_sapi_html(seq, label):
        """HTML for an arm sequence with SapI recognition sites highlighted in red."""
        from html import escape as _esc
        seq_up = seq.upper()
        sites = set()
        for site_str in [SAPI_SITE, SAPI_RC]:
            i = 0
            while True:
                p = seq_up.find(site_str, i)
                if p == -1:
                    break
                for k in range(p, p + 7):
                    sites.add(k)
                i = p + 1

        parts = [_esc(label) + ': <code>']
        for i, ch in enumerate(seq):
            if i in sites:
                parts.append('<span style="color:#c0392b;font-weight:bold">' + _esc(ch) + '</span>')
            else:
                parts.append(_esc(ch))
        parts.append('</code>')
        return ''.join(parts)

    def _amplicon_warning(amps):
        """Warn that a primer pair is predicted to amplify a duplicated locus too."""
        if not amps:
            return ui.span()
        shown = ", ".join("{}{} ~{} bp".format(a["acc"], "*" if a["perfect"] else "",
                                               a["product_size"]) for a in amps[:3])
        if len(amps) > 3:
            shown += ", +{} more".format(len(amps) - 3)
        return ui.div(
            "⚠ may also amplify {} locus/loci: {} (* = perfect match). Verify in "
            "Primer-BLAST before ordering.".format(len(amps), shown),
            class_="ts-warn",
        )

    def _build_genotyping_div(primers, insert_len, stem):
        """Site-level genotyping-primer display, one primer per line; empty span if none.

        Each primer is named {stem}_{pair}_{F|R}; a sequence shared by two pairs is
        flagged on every line that uses it. The external pair binds outside the insert,
        so it gives a WT and an edited product size; junction pairs only exist on the
        edited allele.
        """
        if not primers:
            return ui.span()
        lines = RB.genotyping_primer_lines(primers, stem)
        rows = []
        for ln in lines:
            # flat label/value siblings, matching the param-grid 2-column pattern
            rows.append(ui.div(ln["name"], class_="param-label"))
            rows.append(ui.div(
                ui.tags.code(ln["sequence"]),
                ui.span(" Tm {:.1f}".format(ln["tm"]), style="color:#6c757d"),
                # amber (the .ts-warn text color) marks a primer shared with another pair
                ui.span(" — same as " + ln["note"].split("same sequence as ")[1],
                        style="color:#856404;") if ln["note"] else ui.span(),
                class_="param-value",
            ))
        # per-pair product sizes and spurious-product warnings, once per pair
        for atype in RB.GENO_LABELS:
            p = primers.get(atype)
            if not p:
                continue
            size = int(p["product_size"])
            if atype == "external":
                size_text = "{} bp (WT) vs. {} bp (+insert)".format(size - insert_len, size)
            else:
                size_text = "{} bp".format(size)
            rows.append(ui.div(RB.GENO_TITLES[atype], class_="param-label"))
            rows.append(ui.div(
                ui.span("product: " + size_text, style="color:#6c757d"),
                # a spurious product needs BOTH primers in one duplicated locus
                _amplicon_warning(p.get("offtarget_amplicons") or []),
                class_="param-value",
            ))
        return ui.div(
            ui.div("Genotyping primers", class_="fw-semibold", style="margin-bottom:0.3rem;"),
            ui.div(*rows, class_="param-grid"),
            style="border:1px solid #adb5bd;border-radius:4px;padding:0.5rem 0.75rem;"
                  "margin-bottom:0.5rem;background:#f8f9fa;",
        )

    def _build_guide_divs(site_rows, rid, content, recut_risk):
        """Build guide-panel divs for one tag site.

        Best guide (lowest distance) is always visible.  Guides 2-N are placed
        inside a Bootstrap collapse toggled by a button — no server round-trip.
        Diagram content comes from the pre-computed _guide_content() cache.
        """
        site_rows = site_rows.sort_values("distance")
        rows_list = list(site_rows.iterrows())
        n_extra   = len(rows_list) - 1

        def _one_panel(row, i):
            gid    = str(row["guide_id"])
            cid    = "sel_{}_{}".format(rid, _safe_id(gid))
            dist   = int(row["distance"])
            spacer = str(row["spacer"]).upper()
            best   = i == 0

            cached = content.get(gid, {})
            diag_text = cached.get("diagram", "")
            if diag_text:
                diagram_content = ui.div(
                    ui.HTML("<pre>" + diag_text + "</pre>"), class_="guide-diagram"
                )
            else:
                diagram_content = ui.div("Diagram unavailable — check arm length.", class_="ts-error")

            # warn when an arm was clipped at the sequence boundary
            _req = cached.get("arm_len", 0)
            _short = []
            if _req and cached.get("left_bp", _req) < _req:
                _short.append("5′ ({} bp)".format(cached["left_bp"]))
            if _req and cached.get("right_bp", _req) < _req:
                _short.append("3′ ({} bp)".format(cached["right_bp"]))
            arm_clip_warning = (
                ui.div(
                    "⚠ Short arm at sequence boundary: {} arm(s) truncated "
                    "(requested {} bp).".format(" and ".join(_short), _req),
                    class_="ts-warn",
                ) if _short else ui.span()
            )

            recut_warning = (
                ui.div(
                    "⚠ Recut risk: the insert sequence reconstitutes the guide target "
                    "at the arm/insert junction. Consider a different guide or modifying "
                    "the insert sequence.",
                    class_="ts-warn",
                ) if recut_risk.get(gid, False) else ui.span()
            )

            primer_fallback_warning = (
                ui.div(
                    "⚠ Amplification primers designed to meet Tm requirement ({:g}°C). "
                    "Primer3 not used.".format(cached.get("primer_tm") or 0),
                    class_="ts-warn",
                ) if cached.get("used_fallback", False) else ui.span()
            )

            # advanced amplicon mode: show the two oligos as they will be ordered,
            # since their arms differ from each other and from the tab's arm length
            custom = cached.get("custom_primers")
            if custom:
                custom_primer_display = ui.div(
                    ui.div("Supplied-primer oligos ({} bp 5′ arm / {} bp 3′ arm)".format(
                        custom["fwd_arm"], custom["rev_arm"]), class_="section-hint"),
                    ui.tags.pre("F  {}\nR  {}".format(custom["fwd"], custom["rev"]),
                                style="font-size:0.72rem;white-space:pre-wrap;"
                                      "word-break:break-all;margin:0.2rem 0;"),
                    ui.div("⚠ An arm was extended past its requested length to keep a "
                           "recut-blocking mutation, so the total exceeds the target.",
                           class_="ts-warn") if custom["arm_extended"] else None,
                )
            else:
                custom_primer_display = ui.span()

            # per-guide plasmid-specific warnings (shown inline in the guide card)
            plasmid_warnings = []
            try:
                repair = input.repair_type()
            except Exception:
                repair = ""
            if repair == "plasmid":
                # 3'C guide expression warning
                if spacer.endswith("C"):
                    plasmid_warnings.append(
                        "guide contains 3′C and may be inefficient when expressed from a plasmid"
                    )
                # SapI domestication warning for spacer and arms
                for seq_label, seq_val in [
                    ("spacer", spacer),
                    ("5′ HA", cached.get("left", "")),
                    ("3′ HA", cached.get("right", "")),
                ]:
                    if seq_val and find_internal_sapi(seq_val):
                        plasmid_warnings.append(
                            "internal SapI site in {} — must domesticate before assembly".format(seq_label)
                        )
            plasmid_warning_div = (
                ui.div(
                    *[ui.div("⚠ " + msg, class_="ts-warn") for msg in plasmid_warnings]
                ) if plasmid_warnings else ui.span()
            )

            # arm sequence display with SapI sites highlighted (SapTrap mode only)
            arm_sapi_display = ui.span()
            if repair == "plasmid":
                arm_divs = []
                for arm_label, arm_seq, is_left in [
                    ("5′ HA", cached.get("left", ""), True),
                    ("3′ HA", cached.get("right", ""), False),
                ]:
                    if arm_seq and find_internal_sapi(arm_seq):
                        short = len(arm_seq) <= OLIGO_MAX
                        note = "(auto-domesticated in oligo)" if short else "(include mutation in inner primer)"
                        arm_divs.append(ui.div(
                            ui.HTML(_arm_sapi_html(arm_seq, arm_label)),
                            ui.span(" " + note, style="color:#888;font-size:0.85em"),
                        ))
                if arm_divs:
                    arm_sapi_display = ui.div(
                        *arm_divs,
                        style="font-size:0.85em;margin:0.25rem 0;",
                    )

            specificity = describe_position_isoforms(rid, iso_labels_by_pos.get(), iso_all_labels.get())
            rs3 = _rs3_display(row)
            offt = _offtarget_display(row)

            # an insertion call is void when the insert rebuilds the guide target
            restored = (str(row["recut_block_method"]) == "insertion"
                        and recut_risk.get(gid, False))
            meta_cells = []
            for label, val in [
                ("Spacer", str(row["spacer"])),
                ("PAM", str(row["pam_seq"])),
                ("Strand", str(row["guide_strand"])),
                ("Distance (bp)", str(dist)),
                ("Recut block", "insertion (restores target)" if restored
                 else str(row["recut_block_method"])),
                ("Mutation", RESTORED_DESC if restored else (str(row["mutation_desc"]) or "—")),
            ] + ([(label_with_tip("RS3 score", _RS3_TIP), rs3[2])] if rs3 else []) \
              + [(label_with_tip("Off-targets", _OT_TIP), offt[2])] \
              + ([("Isoforms", specificity)] if specificity else []):
                meta_cells.append(ui.div(label, class_="param-label"))
                meta_cells.append(ui.div(val, class_="param-value"))

            return ui.div(
                ui.div(
                    ui.input_checkbox(cid, "Use this guide", value=best),
                    ui.span("Guide {}".format(i + 1), class_="fw-semibold"),
                    ui.span("{} bp from cut to insert".format(dist), class_="dist-badge"),
                    ui.tooltip(ui.span(rs3[0], class_=rs3[1]), _RS3_TIP,
                               placement="top") if rs3 else None,
                    ui.tooltip(ui.span(offt[0], class_=offt[1]), _OT_TIP, placement="top"),
                    plasmid_warning_div,
                    class_="guide-header",
                ),
                arm_clip_warning,
                recut_warning,
                primer_fallback_warning,
                custom_primer_display,
                arm_sapi_display,
                diagram_content,
                ui.div(*meta_cells, class_="param-grid mt-2"),
                class_="guide-panel{}".format(" guide-best" if best else ""),
            )

        # Best guide always visible
        _, best_row = rows_list[0]
        best_panel  = _one_panel(best_row, 0)

        divs = [best_panel]

        # One caveat per site (not per guide): say plainly what RS3 does and doesn't
        # predict, so a green badge is never read as a knock-in success estimate.
        if _rs3_display(best_row):
            divs.append(ui.div(
                "RS3 predicts Cas9 cutting efficiency, not knock-in/HDR rate. It was trained "
                "on pooled human and mouse screens, so treat it as a relative ranking between "
                "these guides rather than an absolute number. Guides remain ordered by "
                "distance to the insertion site, never by RS3. " + _offtarget_caveat(best_row),
                style="color:#888;font-size:0.78em;margin:0.15rem 0 0.4rem;",
            ))

        # Extra guides in a Bootstrap collapse
        if n_extra > 0:
            collapse_id = "guide-alt-{}".format(rid)
            extra_panels = [
                _one_panel(row, i + 1)
                for i, (_, row) in enumerate(rows_list[1:])
            ]
            toggle_btn = ui.tags.button(
                "{} other guide{} ▾".format(n_extra, "s" if n_extra > 1 else ""),
                class_="btn btn-link btn-sm guide-toggle-btn p-0",
                **{"data-bs-toggle": "collapse",
                   "data-bs-target": "#{}".format(collapse_id),
                   "aria-expanded": "false",
                   "aria-controls": collapse_id},
            )
            collapse_div = ui.div(
                *extra_panels,
                id=collapse_id,
                class_="collapse",
            )
            divs.extend([toggle_btn, collapse_div])

        return divs

    def _download_buttons(loc):
        """Download button per location, or the reasons the primers can't be used.

        A supplied primer that does not anneal to the template is an input error,
        not a score: the oligo table would be wrong, so the download is withheld
        until it is fixed. Guide and site availability are untouched.
        """
        errors = _amplicon_errors()
        if errors:
            return ui.div(
                ui.div(
                    ui.tags.strong("Supplied PCR primers can't be used — no download."),
                    *[ui.div(e) for e in errors],
                    ui.div("Fix the primers above, or switch to Basic primer design.",
                           class_="section-hint"),
                    class_="ts-error",
                ),
            )
        return ui.div(
            ui.download_button(
                "download_sequences_{}".format(loc),
                "⬇ Download reagents (.zip)",
                class_="btn-primary btn-sm",
            ),
        )

    def _selected_rows():
        """(row, left_arm, right_arm) for each selected guide, truncated to the arm length."""
        try:
            arm_len = _effective_arm_len()
        except Exception:
            return []
        try:
            repair = input.repair_type()
        except Exception:
            repair = ""
        return RB.select_rows(reagents_df.get(), selected_guides.get(), arm_len, repair,
                              _bundle_opts()["saptrap_tolerance"])

    def _guide_label(row):
        """Compact guide label: {site}{strand}{distance} e.g. K45+3."""
        return RB.guide_label(row)

    def _insert_tag_name():
        """Tag name for use in oligo filenames; falls back to 'custom'."""
        try:
            name = input.tag_name()
        except Exception:
            name = 'Custom'
        return RB.tag_label(name)

    def _pcr_mode():
        """'basic' or 'advanced' — the amplicon primer mode (basic when unset)."""
        try:
            return input.pcr_mode() or "basic"
        except Exception:
            return "basic"

    def _amplicon_errors():
        """Reasons the supplied amplicon primers can't be used ([] when they can)."""
        try:
            repair = input.repair_type()
        except Exception:
            return []
        return RB.amplicon_errors(repair, _insert_seq(), _bundle_opts())

    def _bundle_opts():
        """The repair-specific inputs as reagent_bundle options (defaults where unset)."""
        opts = dict(RB.OPTION_DEFAULTS)
        readers = {
            "pcr_tm": lambda: float(input.pcr_tm()),
            # both tabs' inputs exist in the DOM at once, so the mode picks which
            # phosphate checkbox counts
            "pcr_phos": lambda: bool(input.pcr_adv_phos() if _pcr_mode() == "advanced"
                                     else input.pcr_phos()),
            "pcr_fwd_ext": lambda: input.pcr_fwd_ext().strip().upper(),
            "pcr_rev_ext": lambda: input.pcr_rev_ext().strip().upper(),
            "pcr_mode": _pcr_mode,
            "pcr_arm": lambda: int(input.pcr_arm()),
            "pcr_fwd_primer": lambda: input.pcr_fwd_primer().strip().upper(),
            "pcr_rev_primer": lambda: input.pcr_rev_primer().strip().upper(),
            "pcr_fwd_arm": lambda: int(input.pcr_fwd_arm()),
            "pcr_rev_arm": lambda: int(input.pcr_rev_arm()),
            "saptrap_tm": lambda: float(input.saptrap_tm()),
            "saptrap_tolerance": lambda: float(input.saptrap_arm_tolerance()) / 100.0,
            "saptrap_genbank": lambda: bool(input.saptrap_genbank()),
        }
        # an input absent from the current repair panel keeps its default
        for key, read in readers.items():
            try:
                opts[key] = read()
            except Exception:
                pass
        return opts

    def _build_zip():
        """Produce ZIP bytes: always HA + guides TSVs; oligos when applicable."""
        repair = input.repair_type()
        rn = run_name.get() or 'run'
        tag = _insert_tag_name()
        try:
            arm_len = _effective_arm_len()
        except Exception:
            arm_len = None
        files = RB.build_files(
            _selected_rows(), RB.single_names(rn, tag), repair, _insert_seq(), tag, arm_len,
            _bundle_opts(), genotyping=genotyping_results.get(), df=reagents_df.get(),
            region_fa=genomic_path.get(), genewise=genewise_path.get(),
        )
        return RB.write_zip(files)
