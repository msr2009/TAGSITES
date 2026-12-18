"""batch_setup_server.py — Setup tab of the batch app.

Resolves a pasted or uploaded protein list against the proteome database
(scripts/batch_inputs.py), lets the user pick among a gene's products, and writes the batch
file (scripts/batch_state.py). Opening a saved batch skips all of that. Either way the batch
lands in the shared state and the Progress tab takes over.
"""

import os
import sys
import time
from pathlib import Path

from shiny import module, reactive, render, ui

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))
import batch_bundle as BB  # noqa: E402
import batch_inputs as BI  # noqa: E402
import batch_state as BS  # noqa: E402
import proteome_db as P  # noqa: E402
import reagent_bundle as RB  # noqa: E402

from modules.batch_setup_ui import _inline  # noqa: E402
from modules.setup_server import _off_loop  # noqa: E402
from modules.ui_helpers import compact_file_input, primer_report_ui  # noqa: E402

_TAGS = RB.load_tag_table()


def _slug(name):
    """An insert name as an input-id fragment ('attL::mStayGold::attR' -> 'attL_mStayGold_attR')."""
    return "".join(c if c.isalnum() else "_" for c in str(name))


def _insert_dna(card, name):
    """The DNA of one of a card's inserts: library tag, the card's custom field, or raw DNA."""
    if name in _TAGS:
        return _TAGS[name].upper()
    if name == "Custom":
        return (card.get("custom_insert") or "").strip().upper()
    return str(name).strip().upper()


def _entry_note(e):
    """Short status text for one resolved entry."""
    if e.get("duplicate_of"):
        return "duplicate of {} (dropped)".format(e["duplicate_of"])
    if e["source"] == "missing":
        return "not in database"
    if e.get("reagent_status") != "success":
        return "in database · reagent design failed"
    return "in database"


@module.server
def batch_setup_server(input, output, session, bstate):
    """bstate: shared {"path", "data"} dict plus reactive "rev" (refresh) and "start" (run)."""
    entries = reactive.Value([])        # resolved entries, before the batch is saved
    listing = reactive.Value(0)         # bumped to refresh the saved-batch list
    db_rev = reactive.Value(0)          # bumped when the database in use changes

    # ── proteome database ────────────────────────────────────────────────────
    @render.ui
    def db_card():
        """The database in use: path, build, protein / gene counts, reference genome."""
        db_rev.get()
        ref = BS._load_batch_config().get("reference_data", {})
        genome = " ".join(x for x in (ref.get("ensembl_species"), ref.get("ensembl_assembly"))
                          if x) or "—"
        try:
            d = P.describe()
        except Exception as e:
            return ui.p("No database: {}".format(e), class_="text-danger small")
        rows = [("File", ui.tags.code(d["path"])),
                ("Contents", "{:,} proteins · {:,} genes · {:.1f} GB".format(
                    d["proteins"], d["genes"], d["size_gb"])),
                ("Built", "{} (commit {}; stages {})".format(
                    d.get("built", "?"), d.get("git_commit", "?"), d.get("stages", "?"))),
                ("Species", "{} — reference genome the arms are rebuilt from".format(genome))]
        return ui.tags.table(*[ui.tags.tr(ui.tags.td(k), ui.tags.td(v)) for k, v in rows],
                             class_="ts-db-info")

    def _switch_db(path, why):
        """Use another database file; True on success (a notification either way)."""
        if os.path.realpath(str(path)) == os.path.realpath(str(P.default_path())):
            return True
        try:
            P.set_default_path(path)
        except Exception as e:
            ui.notification_show("Could not use {}: {}".format(path, e), type="error",
                                 duration=10)
            return False
        db_rev.set(db_rev.get() + 1)
        ui.notification_show("{}: now using {}".format(why, path), duration=6)
        return True

    @reactive.effect
    @reactive.event(input.use_db)
    def _use_db():
        """Switch to the database path typed in panel 0; earlier lookups no longer apply."""
        path = os.path.expanduser(input.db_path().strip())
        if not path:
            ui.notification_show("Enter the path of a proteome .sqlite3 file.", type="warning")
            return
        if _switch_db(path, "Database changed"):
            entries.set([])

    # ── defaults ─────────────────────────────────────────────────────────────
    @reactive.effect
    def _default_name():
        """Fill the batch name with batch_YYYYMMDD once."""
        with reactive.isolate():
            if not input.batch_name():
                ui.update_text("batch_name", value=time.strftime("batch_%Y%m%d"))

    # ── reagent sets ─────────────────────────────────────────────────────────
    # one card per set; ids are handed out once and never reused, so a stale click count
    # from a removed card can never be read back as a fresh press
    counter = {"n": 0}
    seen = {}                           # card id -> last seen remove-button count

    def _new_card():
        """A card at the app's defaults (ssODN / FLAG)."""
        counter["n"] += 1
        return {"id": counter["n"], "label": "", "repair_type": "ssodn",
                "arm_length": RB.ARM_DEFAULTS.get("ssodn", 45),
                "inserts": ["FLAG"] if "FLAG" in _TAGS else list(_TAGS)[:1],
                "custom_insert": "", "primers": {}}

    def _as_card(rset):
        """A saved reagent set as a card."""
        counter["n"] += 1
        repair = rset.get("repair_type") or "ha"
        return {"id": counter["n"], "label": rset.get("label") or "", "repair_type": repair,
                "arm_length": int(rset.get("arm_length") or RB.ARM_DEFAULTS.get(repair, 500)),
                "inserts": list(rset.get("inserts") or []),
                "custom_insert": rset.get("custom_insert") or "",
                "primers": dict(rset.get("primers") or {})}

    cards = reactive.Value([_new_card()])

    def _snapshot():
        """The cards with each one's values read back from its inputs."""
        out = []
        with reactive.isolate():
            for c in cards.get():
                c, i = dict(c), c["id"]
                # the primer inputs that exist are the ones drawn for the inserts this card
                # was last rendered with, so they are read before `inserts` is overwritten
                c["primers"] = _read_primers(c)
                for key, stem in (("label", "rs_label"), ("repair_type", "rs_repair"),
                                  ("arm_length", "rs_arm"), ("custom_insert", "rs_custom"),
                                  ("inserts", "rs_inserts")):
                    try:
                        v = input["{}_{}".format(stem, i)]()
                    except Exception:
                        continue
                    if v is not None:
                        c[key] = list(v) if key == "inserts" else v
                out.append(c)
        return out

    def _read_primers(card, live=False):
        """{insert name: {"fwd", "rev"}} read back from one card's primer inputs.

        A name whose inputs are not on screen (another repair type, an insert added since
        the last redraw) keeps whatever the card already held, so switching away and back
        never loses typing. live=True reads reactively, for the report that updates as the
        user types; the default isolates, for snapshots.
        """
        i = card["id"]
        out = dict(card.get("primers") or {})
        for name in list(card.get("inserts") or []):
            entry = dict(out.get(name) or {})
            for side in ("fwd", "rev"):
                iid = "rs_p{}_{}_{}".format(side, i, _slug(name))
                try:
                    v = input[iid]() if live else _isolated(iid)
                except Exception:
                    continue
                if v is not None:
                    entry[side] = str(v).strip().upper()
            if entry.get("fwd") or entry.get("rev"):
                out[name] = entry
            else:
                out.pop(name, None)
        return out

    def _isolated(iid):
        """One input's value, read without taking a reactive dependency."""
        with reactive.isolate():
            return input[iid]()

    def _card_ui(c, n, removable):
        """One reagent-set card: name, repair template, arm length, inserts."""
        i = c["id"]
        choices = list(_TAGS) + ["Custom"]
        body = [
            ui.div(ui.span("Set {}".format(n), class_="ts-set-n"),
                   ui.input_text("rs_label_{}".format(i), None, value=c.get("label", ""),
                                 placeholder="name (optional) — labels this set's files"),
                   ui.input_action_button("rs_del_{}".format(i), "✕", disabled=not removable,
                                          class_="btn-sm btn-outline-danger"),
                   class_="ts-set-head"),
            ui.div(ui.input_radio_buttons(
                "rs_repair_{}".format(i), None,
                {"ha": "Homology arms", "ssodn": "ssODN", "amplicon": "PCR amplicon",
                 "plasmid": "SapTrap plasmid"},
                selected=c.get("repair_type", "ssodn"), inline=True, width="100%"),
                class_="ts-repair"),
            _inline(ui.tags.label("Arm length (bp)", class_="form-label"),
                    ui.input_numeric("rs_arm_{}".format(i), None, min=20, max=1000,
                                     value=int(c.get("arm_length") or 45))),
            ui.input_selectize("rs_inserts_{}".format(i), "Insert(s)", choices=choices,
                               selected=list(c.get("inserts") or []), multiple=True,
                               width="100%"),
        ]
        # the custom field appears once Custom is among this set's inserts
        if "Custom" in (c.get("inserts") or []):
            body.append(ui.input_text("rs_custom_{}".format(i), "Custom insert DNA",
                                      value=c.get("custom_insert", ""), width="100%"))
        if c.get("repair_type") == "amplicon":
            body.append(_primer_block(c))
        return ui.div(*body, class_="ts-set-card")

    def _primer_block(c):
        """Supplied PCR primers for an amplicon set: one pair per insert, plus its verdict.

        Left blank, the binding regions are designed from the template as before. They are
        offered because an anchored auto-design cannot always win — the attL/attR ends are
        82% GC, so every candidate of 18 nt or more is above the Tm ceiling and the
        fallback emits a 17-mer that amplifies poorly.
        """
        i = c["id"]
        rows = []
        for name in list(c.get("inserts") or []):
            entry = (c.get("primers") or {}).get(name) or {}
            rows.append(ui.div(name, class_="ts-primer-insert"))
            for side, label in (("fwd", "Forward"), ("rev", "Reverse")):
                rows += [
                    ui.div(label, class_="pcr-row-label"),
                    ui.input_text("rs_p{}_{}_{}".format(side, i, _slug(name)), None,
                                  value=entry.get(side, ""),
                                  placeholder="anneals to the {} strand — blank to design "
                                              "it".format("top" if side == "fwd" else "bottom")),
                ]
        if not rows:
            return ui.div("Choose an insert to enter its primers.", class_="section-hint")
        return ui.div(
            ui.div("PCR primers (optional — both of a pair, or neither)",
                   class_="ts-primer-title"),
            ui.div(*rows, class_="ts-primer-grid"),
            class_="ts-primer-block",
        )

    def _primer_checks(card, live=False):
        """[(insert name, [(level, text)], blocking)] for one amplicon card's primers.

        blocking is True when a pair was entered that cannot be used — a half-entered pair
        or one that does not anneal to that insert's template. An insert left blank yields
        no entry at all, since designing its primers is the default.
        """
        if (card.get("repair_type") or "") != "amplicon":
            return []
        primers = _read_primers(card, live=live)
        arm = int(card.get("arm_length") or RB.ARM_DEFAULTS.get("amplicon", 35))
        out = []
        for name in list(card.get("inserts") or []):
            entry = primers.get(name) or {}
            if not (entry.get("fwd") or entry.get("rev")):
                continue
            dna = _insert_dna(card, name)
            if not (entry.get("fwd") and entry.get("rev")):
                missing = "forward" if not entry.get("fwd") else "reverse"
                out.append((name, [("error", "✖ The {} primer is missing — enter both of a "
                                             "pair, or neither.".format(missing))], True))
                continue
            opts = RB.supplied_primer_opts(None, entry, arm)
            lines = RB.primer_report(dna, opts)
            blocking = bool(RB.amplicon_errors("amplicon", dna, opts)) or not dna
            out.append((name, lines, blocking))
        return out

    @render.ui
    def primer_reports():
        """Live binding verdicts for every supplied primer pair, across all sets."""
        blocks = []
        for n, c in enumerate(cards.get()):
            for name, lines, _ in _primer_checks(c, live=True):
                blocks.append(ui.div(
                    ui.div("Set {} · {}".format(n + 1, name), class_="ts-primer-verdict-head"),
                    *primer_report_ui(lines),
                    class_="ts-primer-verdict"))
        return ui.div(*blocks)

    @render.ui
    def reagent_cards():
        """Every reagent set, drawn from the card state (never from the inputs)."""
        cur = cards.get()
        # redrawing an action button resets its count, so the remove baselines go with it
        seen.clear()
        return ui.div(*[_card_ui(c, n + 1, len(cur) > 1) for n, c in enumerate(cur)])

    @reactive.effect
    @reactive.event(input.add_set)
    def _add_set():
        """Append a card, keeping what is typed in the others."""
        cards.set(_snapshot() + [_new_card()])
        seen.clear()

    @reactive.effect
    def _remove_set():
        """Drop the card whose ✕ was pressed; the first pass after a redraw only takes
        baselines, since re-rendering a button resets its count."""
        ids = [c["id"] for c in cards.get()]
        fired = None
        for i in ids:
            try:
                n = int(input["rs_del_{}".format(i)]())
            except Exception:
                n = 0
            if i in seen and n > seen[i]:
                fired = i
            seen[i] = n
        if fired is None or len(ids) < 2:
            return
        cards.set([c for c in _snapshot() if c["id"] != fired])
        seen.clear()

    @reactive.effect
    def _repair_changed():
        """Arm length follows the repair type's default, as in the Reagents tab."""
        for c in cards.get():
            i = c["id"]
            try:
                repair = input["rs_repair_{}".format(i)]()
            except Exception:
                continue
            if repair and repair != c["repair_type"]:
                with reactive.isolate():
                    rows = [dict(x, repair_type=repair,
                                 arm_length=RB.ARM_DEFAULTS.get(repair, 500))
                            if x["id"] == i else x for x in _snapshot()]
                ui.update_numeric("rs_arm_{}".format(i),
                                  value=RB.ARM_DEFAULTS.get(repair, 500))
                cards.set(rows)
                return

    @reactive.effect
    def _inserts_changed():
        """Redraw a card when its conditional fields must follow the insert list: the custom
        DNA field, and an amplicon set's per-insert primer rows."""
        for c in cards.get():
            try:
                sel = list(input["rs_inserts_{}".format(c["id"])]() or [])
            except Exception:
                continue
            had = list(c.get("inserts") or [])
            if ("Custom" in sel) != ("Custom" in had) or (
                    c.get("repair_type") == "amplicon" and sel != had):
                cards.set(_snapshot())
                seen.clear()
                return

    def _collect_sets():
        """The cards as reagent sets, or None after reporting what is missing."""
        out = []
        for n, c in enumerate(_snapshot()):
            inserts = list(c.get("inserts") or [])
            custom = (c.get("custom_insert") or "").strip()
            if "Custom" in inserts and not custom:
                ui.notification_show("Enter the custom insert DNA.", type="warning")
                return None
            repair = c.get("repair_type") or "ha"
            # a supplied pair that cannot be used stops the batch here, where the template
            # is already known — not at Output, where it would cost a whole review pass
            bad = [(name, lines) for name, lines, blocking in _primer_checks(c) if blocking]
            if bad:
                name, lines = bad[0]
                reason = next((t for lvl, t in lines if lvl == "error"), "primer check failed")
                ui.notification_show("Set {} · {}: {}".format(n + 1, name, reason.lstrip("✖ ")),
                                     type="error", duration=10)
                return None
            out.append({"label": (c.get("label") or "").strip(), "repair_type": repair,
                        "arm_length": int(c.get("arm_length")
                                          or RB.ARM_DEFAULTS.get(repair, 500)),
                        "inserts": inserts, "custom_insert": custom,
                        "primers": _read_primers(c) if repair == "amplicon" else {}})
        labels = [BS.set_label(s) for s in out]
        # sets share a folder name when their labels collide, so one would overwrite the other
        if len(out) > 1 and len(set(labels)) != len(labels):
            ui.notification_show("Two reagent sets would be named '{}'; give them different "
                                 "names.".format(next(l for l in labels if labels.count(l) > 1)),
                                 type="error", duration=8)
            return None
        return out

    def _settings_from_sets(sets):
        """Reagent keys of a batch's settings: the sets, plus the first as the old flat keys
        so a build without reagent sets still reads the batch."""
        first = sets[0]
        return {"reagent_sets": sets, "repair_type": first["repair_type"],
                "arm_length": first["arm_length"], "inserts": first["inserts"],
                "custom_insert": first["custom_insert"]}

    @render.ui
    def apply_sets():
        """Button to write the cards onto the batch already open (none when there is none)."""
        bstate["rev"].get()
        if not bstate.get("path"):
            return ui.div()
        return ui.input_action_button("apply_open", "Apply to open batch",
                                      class_="btn-sm btn-outline-success")

    @reactive.effect
    @reactive.event(input.apply_open)
    def _apply_open():
        """Replace the open batch's reagent sets; sites, guides and statuses are untouched."""
        path, data = bstate.get("path"), bstate.get("data")
        sets = _collect_sets()
        if not path or not data or sets is None:
            return
        data.setdefault("settings", {}).update(_settings_from_sets(sets))
        BS.save_batch(path, data)
        bstate["rev"].set(bstate["rev"].get() + 1)
        ui.notification_show("{}: {} reagent set(s) saved. Output reagents to build "
                             "them.".format(data["name"], len(sets)), duration=6)

    # ── open a saved batch ───────────────────────────────────────────────────
    @render.ui
    def open_batch_card():
        """Select of saved batches under the batch folder, newest first."""
        listing.get()
        rows = BS.list_batches()
        upload = ui.div(
            ui.div(ui.span("— or upload —"), class_="or-divider"),
            compact_file_input("batch_zip", "Batch ZIP (⬇ Batch in Review)", accept=[".zip"]),
        )
        if not rows:
            return ui.div(ui.p("No saved batches in {}".format(BS.batch_root()),
                               class_="section-hint"), upload)
        choices = {r["path"]: "{} · {}/{} accepted · {}".format(
            r["name"], r["accepted"], r["n"], r["created"]) for r in rows}
        return ui.div(
            ui.div(
                ui.div(ui.input_select("open_path", None, choices=choices, width="100%"),
                       style="flex:1; min-width:0;"),
                ui.input_action_button("open_batch", "Open batch", class_="btn-primary btn-sm"),
                class_="ts-inline-row", style="flex-wrap:nowrap;"),
            ui.p("Settings and product choices come from the saved file; finished "
                 "proteins are not exported again.", class_="section-hint"),
            upload,
        )

    def _hand_over(path):
        """Put a batch file in the shared state and resume it in Progress."""
        data = BS.load_batch(path)
        # a batch made with another database reopens on that one (when it is still there)
        db = data.get("settings", {}).get("proteome_db")
        if db and os.path.exists(db):
            _switch_db(db, "Batch '{}' was made with another database".format(data["name"]))
        elif db:
            ui.notification_show("Batch database {} is missing; using {}".format(
                db, P.default_path()), type="warning", duration=10)
        # panel 3 shows the batch's own sets, so they can be edited and reapplied
        cards.set([_as_card(s) for s in BS.reagent_sets(data.get("settings", {}))])
        seen.clear()
        bstate["path"], bstate["data"] = path, data
        bstate["rev"].set(bstate["rev"].get() + 1)
        bstate["start"].set(bstate["start"].get() + 1)
        ui.update_navset("main_tabs", selected="progress", session=session.root_scope())

    @reactive.effect
    @reactive.event(input.batch_zip)
    async def _load_zip():
        """Restore an uploaded batch ZIP under the batch folder, then open it."""
        info = input.batch_zip()
        if not info:
            return
        zpath = info[0]["datapath"]
        if not BB.is_batch_zip(zpath):
            ui.notification_show("Not a batch ZIP (no BATCH_MANIFEST.json). A single-protein "
                                 "bundle opens in the single-protein app.", type="error",
                                 duration=8)
            return
        ui.notification_show("Restoring batch…", id="batch_unpack", duration=None)
        try:
            path = await _off_loop(BB.unpack, zpath)
        except Exception as e:
            ui.notification_show("Could not restore the batch: {}".format(e), type="error",
                                 duration=10)
            return
        finally:
            ui.notification_remove("batch_unpack")
        listing.set(listing.get() + 1)
        _hand_over(path)

    @reactive.effect
    @reactive.event(input.open_batch)
    def _open():
        """Load a saved batch into the shared state and resume it in Progress."""
        path = input.open_path()
        if not path or not os.path.exists(path):
            return
        _hand_over(path)

    # ── resolve a new list ───────────────────────────────────────────────────
    @reactive.effect
    @reactive.event(input.list_file)
    def _read_upload():
        """Copy an uploaded list into the text box, where it can still be edited."""
        info = input.list_file()
        if info:
            ui.update_text_area("protein_list", value=Path(info[0]["datapath"]).read_text())

    @reactive.effect
    @reactive.event(input.resolve)
    async def _resolve():
        """Look every term up in the database off the event loop."""
        parsed = BI.parse_list(input.protein_list(), _TAGS)
        if not parsed:
            ui.notification_show("Paste or upload at least one protein.", type="warning")
            return
        try:
            res = await _off_loop(BI.resolve, parsed, budget=120)
        except Exception as e:
            ui.notification_show("Lookup failed: {}".format(e), type="error", duration=10)
            return
        entries.set(res)

    @render.ui
    def resolved_card():
        """Resolution table: input, chosen product (dropdown when several), status, insert."""
        ents = entries.get()
        if not ents:
            return ui.div()
        rows = []
        for i, e in enumerate(ents):
            # a gene with several products gets a dropdown, preselected per batch_inputs
            if len(e["choices"]) > 1 and not e.get("duplicate_of"):
                pick = ui.input_select("pick_{}".format(i), None, width="100%",
                                       choices={c["id"]: BI.choice_label(c)
                                                for c in e["choices"]},
                                       selected=e["product_id"])
            elif e["choices"]:
                pick = BI.choice_label(e["choices"][0])
            else:
                pick = "—"
            note = _entry_note(e)
            cls = ("text-danger" if e["source"] == "missing" or "failed" in note
                   else "text-muted" if e.get("duplicate_of") else "")
            rows.append(ui.tags.tr(
                ui.tags.td(e["input"]), ui.tags.td(e.get("gene") or ""),
                ui.tags.td(pick, style="min-width:340px"),
                ui.tags.td(note, class_=cls), ui.tags.td(e.get("insert") or "batch default")))
        n_db = sum(e["source"] == "db" and not e.get("duplicate_of") for e in ents)
        n_miss = sum(e["source"] == "missing" for e in ents)
        n_dup = sum(bool(e.get("duplicate_of")) for e in ents)
        return ui.div(
            ui.div("{} in database · ".format(n_db),
                   ui.span("{} not found".format(n_miss), class_="ts-miss" if n_miss else ""),
                   " · {} duplicate".format(n_dup), class_="ts-resolved-summary"),
            ui.div(
                ui.tags.table(
                    ui.tags.thead(ui.tags.tr(*[ui.tags.th(h) for h in
                                               ("Input", "Gene", "Product", "Status",
                                                "Insert")])),
                    ui.tags.tbody(*rows), class_="table table-sm table-hover ts-resolved"),
                class_="ts-resolved-wrap"),
        )

    def _chosen_entries():
        """Resolved entries with each dropdown's product applied, duplicates re-marked."""
        out = []
        for i, e in enumerate(entries.get()):
            if len(e["choices"]) > 1 and not e.get("duplicate_of"):
                try:
                    pid = input["pick_{}".format(i)]()
                except Exception:
                    pid = e["product_id"]
                if pid and pid != e["product_id"]:
                    e = BI.choose(e, pid)
            out.append(e)
        return BI.mark_duplicates(out)

    # ── save & continue ──────────────────────────────────────────────────────
    @reactive.effect
    @reactive.event(input.save_continue)
    def _save():
        """Write the batch file, then hand over to Progress."""
        ents = _chosen_entries()
        if not ents:
            ui.notification_show("Look up a protein list first.", type="warning")
            return
        name = BS.safe_name(input.batch_name() or time.strftime("batch_%Y%m%d"))
        if BS.batch_file(name).exists():
            ui.notification_show("A batch named '{}' exists; open it or choose another "
                                 "name.".format(name), type="error", duration=8)
            return
        sets = _collect_sets()
        if sets is None:
            return
        if input.ebi_for_missing() and not input.email().strip():
            ui.notification_show("EBI analyses need an email address.", type="warning")
            return
        settings = {**_settings_from_sets(sets),
                    "ebi_for_missing": bool(input.ebi_for_missing()),
                    "email": input.email().strip(),
                    "site_filters": {
                        "n_suggested": max(1, int(input.n_suggested() or 3)),
                        "nterm_policy": input.filt_nterm_policy(),
                        "cterm_policy": input.filt_cterm_policy(),
                        # the policies subsume the old per-end checkboxes; the boolean keys
                        # stay so a batch written here still loads in an older build
                        "no_nterm": input.filt_nterm_policy() == "block",
                        "no_cterm": input.filt_cterm_policy() == "block",
                        "guide_within": int(input.filt_guide_bp() or 0) if input.filt_guide()
                        else 0,
                        "constitutive_only": bool(input.filt_constitutive()),
                        "mask_signal": bool(input.filt_mask_signal()),
                        "mask_tm": bool(input.filt_mask_tm()),
                        "mask_inside": bool(input.filt_mask_inside()),
                        "mask_outside": bool(input.filt_mask_outside()),
                        "mask_domain": bool(input.filt_mask_domain()),
                        "mask_uniprot": bool(input.filt_mask_uniprot())},
                    "proteome_db": str(P.default_path())}
        path = BS.new_batch(name, settings, ents)
        bstate["path"], bstate["data"] = path, BS.load_batch(path)
        bstate["rev"].set(bstate["rev"].get() + 1)
        bstate["start"].set(bstate["start"].get() + 1)
        listing.set(listing.get() + 1)
        ui.update_navset("main_tabs", selected="progress", session=session.root_scope())
