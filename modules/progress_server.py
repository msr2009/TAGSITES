"""progress_server.py — Shiny module server for the Progress tab.

Thin reactive layer: loads the run JSON via shared_json, polls the status
file every 2 s while tasks are running, and renders a collapsible accordion
with one panel per job (status badge always visible; params hidden by default).
All data-shaping is delegated to progress_logic.py.
"""

import asyncio
import json
import os
import sys
import threading
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from utils.bundle import make_bundle

from shiny import module, reactive, render, ui

# ensure scripts/ is importable from the app context
sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))
import run_status as _run_status
from task_runners import TASK_RUNNERS, afdb_presearch
from progress import make_status_reporter, report as _progress_report

from modules.progress_logic import (display_params, loaded_unfinished_line, parse_run,
                                    resume_outcome_line, status_label)
from modules.setup_ui import label_with_tip
from modules.json_card import json_upload_card as _json_upload_card


# ── helpers ───────────────────────────────────────────────────────────────────

def _status_badge(state):
    """Return a colored status badge element for an accordion title."""
    return ui.tags.span(state, class_=f"status-badge status-{state}")


def _stage_chip(stage):
    """Return a small muted stage chip, or empty span when no stage is set."""
    if not stage or stage in ("done", "failed"):
        return ui.span()
    return ui.tags.span(stage, class_="stage-chip")


def _param_grid(args, global_block, analysis=None):
    """Build a read-only 2-column grid of per-job parameters."""
    params = display_params(args, global_block, analysis=analysis)
    if not params:
        return ui.p("No configurable parameters.", class_="section-hint")
    cells = []
    for k, v in params.items():
        cells.append(ui.div(k.replace("_", " "), class_="param-label"))
        cells.append(ui.div(str(v) if v != "" else "—", class_="param-value"))
    return ui.div(*cells, class_="param-grid")


# analyses whose runner reattaches to a saved remote job (EBI, BioLib) via resume_job_ids
RESUMABLE = ("blast", "domains", "topology", "reagents")

# the two pseudo-tasks shown for a run loaded from the proteome database
DB_TASKS = ("Analyses_db", "Reagents_db")


def _db_grid(prov):
    """A read-only grid of where a precomputed run came from (database, protein, build)."""
    cells = []
    for k in ("id", "accession", "gene_name", "kind", "built", "git_commit", "path"):
        if prov.get(k):
            cells.append(ui.div(k.replace("_", " "), class_="param-label"))
            cells.append(ui.div(str(prov[k]), class_="param-value"))
    return ui.div(*cells, class_="param-grid")


def _build_body(task, global_block, entry):
    """Build the full accordion panel body: param grid + log textarea + re-run button."""
    if task.get("analysis") == "proteome_db":
        # precomputed: nothing to re-run, so no button and no parameters
        return ui.div(_db_grid(global_block.get("proteome_db", {})),
                      ui.tags.textarea(entry.get("log", ""), readonly=True, class_="task-log",
                                       rows=6, id=f"task-log-{task['id']}"))
    children = [_param_grid(task["args"], global_block, analysis=task.get("analysis"))]
    log = entry.get("log", "")
    children.append(
        ui.tags.textarea(
            log,
            readonly=True,
            class_="task-log",
            rows=6,
            id=f"task-log-{task['id']}",
        )
    )
    buttons = [ui.input_action_button(
        f"rerun_{task['id']}", "↻ Re-run",
        class_="btn-outline-warning btn-sm mt-2 me-2",
        title="Submit a new job, abandoning any job already submitted",
    )]
    if task.get("analysis") in RESUMABLE:
        buttons.append(ui.input_action_button(
            f"check_{task['id']}", "⟳ Check status",
            class_="btn-outline-secondary btn-sm mt-2",
            title="Check the already-submitted job once; fetch its results if it has finished",
        ))
    children.append(ui.div(*buttons))
    return ui.div(*children)


# ── module server ─────────────────────────────────────────────────────────────

@module.server
def progress_server(input, output, session, shared_json, shared_results_trigger,
                     shared_autostart=None):

    # per-session state derived from the loaded JSON
    global_block = reactive.Value({})
    working_dir  = reactive.Value("")
    run_name     = reactive.Value(None)
    task_list    = reactive.Value([])   # [{"id","analysis","args","output"}, ...]
    db_mode      = reactive.Value(False)  # True for a run loaded from the proteome database

    # tasks waiting for their current run to finish before rerunnning
    _pending_single = reactive.Value(frozenset())
    _click_baseline = {}   # {tid: click_count captured at last action} — plain dict
    _baseline_tick  = reactive.Value(0)  # bumped on each launch to trigger re-sync

    # {tid: generation number} — bumped each time a running task's re-run button
    # is clicked, so the (still in-flight) prior attempt's eventual result is
    # recognized as stale and discarded instead of overwriting the new attempt
    _task_gen = {}

    # {tid: number of _run_one threads alive in THIS session}. A "running" status read
    # from a reopened bundle has no thread behind it; only this tells the two apart.
    _live = {}
    _live_lock = threading.Lock()

    def _live_change(tid, delta):
        """Count a _run_one thread for tid in (+1) or out (-1)."""
        with _live_lock:
            _live[tid] = _live.get(tid, 0) + delta
            if _live[tid] <= 0:
                _live.pop(tid, None)

    def _is_live(tid):
        """True while a thread of this session is actually running tid."""
        with _live_lock:
            return _live.get(tid, 0) > 0

    def _any_live():
        """True while any task has a thread running in this session."""
        with _live_lock:
            return bool(_live)

    # {tid: resume_seq last shown as a toast} — avoids re-notifying on every 2 s poll
    _resume_seq_seen = {}

    # path most recently fully parsed by _parse_json — lets other effects (e.g.
    # auto-launch) confirm working_dir/run_name reflect the *current* shared_json
    # instead of racing against still-stale values left over from a prior run
    _parsed_path = reactive.Value("")

    # ── parse JSON whenever the shared path changes ────────────────────────────

    @reactive.effect
    @reactive.event(shared_json)
    def _parse_json():
        """Extract global block and task list from the loaded run JSON."""
        path = shared_json.get()
        if not path:
            return
        try:
            with open(path) as f:
                j = json.load(f)
        except Exception:
            return

        gb, tasks = parse_run(j)
        # a precomputed run shows two tasks, Analyses and Reagents, instead of the real ones
        is_db = gb.get("source") == "proteome_db"
        if is_db:
            tasks = [{"id": tid, "analysis": "proteome_db", "args": {}, "output": path}
                     for tid in DB_TASKS]
        db_mode.set(is_db)
        global_block.set(gb)
        working_dir.set(gb.get("working_dir", ""))
        run_name.set(gb.get("run_name", ""))
        task_list.set(tasks)

        # seed any not-yet-seen tasks as "pending" in the status file
        wd, rn = gb.get("working_dir", ""), gb.get("run_name", "")
        if wd and rn:
            for t in tasks:
                entry = _run_status.load_status(wd, rn).get(t["id"], {})
                if not entry:
                    # a precomputed run opened from a file has nothing left to wait for
                    _run_status.update_task(wd, rn, t["id"],
                                            status="success" if is_db else "pending", job_ids=[],
                                            message="", output=t["output"],
                                            log="loaded from a saved run" if is_db else "")
                elif (not is_db and entry.get("status") in ("running", "queued")
                      and not _is_live(t["id"])):
                    # unfinished at save time and nothing in this session is working on it:
                    # say so in the log, and stop calling it "running"
                    note = loaded_unfinished_line(entry)
                    log = entry.get("log", "")
                    if not log.rstrip().endswith(note):
                        log = (log + "\n" if log else "") + note
                    _run_status.update_task(wd, rn, t["id"], status="queued", log=log,
                                            message=note)
        _parsed_path.set(path)

    # ── upload handler ─────────────────────────────────────────────────────────

    @reactive.effect
    @reactive.event(input.upload_json)
    def _handle_upload():
        """Validate and store an uploaded JSON path in shared state."""
        info = input.upload_json()
        if not info:
            return
        path = info[0]["datapath"]
        from utils.bundle import validate_run_json
        error = validate_run_json(path)
        if error:
            ui.notification_show(error, type="error", duration=8)
            return
        shared_json.set(path)

    # ── shared task runner (used by both extended tasks) ──────────────────────

    def _is_current_attempt(tid, gen):
        """True unless a newer attempt of this task has since been requested via re-run."""
        return gen is None or _task_gen.get(tid) == gen

    def _run_one(task, wd, rn, gen=None):
        """Run a single task synchronously, writing status updates to the status file.

        Before (re)launching, checks for EBI job IDs persisted from a previous
        attempt (e.g. after reloading a bundle whose task never finished) and
        passes them to the runner so it can reattach instead of resubmitting.

        gen, if given, is this attempt's generation number for the task (bumped by
        an explicit re-run click); a stale attempt superseded by a newer one stops
        writing status updates once it finally returns, so it can't clobber the
        newer attempt's result. There is no cooperative cancellation of the runner
        itself — the stale attempt keeps running in its thread until it returns.
        """
        tid      = task["id"]
        analysis = task["analysis"]
        args     = task["args"]
        output   = task["output"]
        runner   = TASK_RUNNERS.get(analysis)
        if not _is_current_attempt(tid, gen):
            return
        if runner is None:
            _run_status.update_task(wd, rn, tid, status="failed",
                                    message=f"Unknown analysis type '{analysis}'",
                                    log=f"ERROR: Unknown analysis type '{analysis}'")
            return

        prev_entry = _run_status.load_status(wd, rn).get(tid, {})
        # only offer resume IDs for a task that didn't finish last time — an explicit
        # re-run of an already-successful task should resubmit fresh, not reattach
        # to the old (already-consumed) job.
        resume_job_ids = []
        if prev_entry.get("status") != "success":
            resume_job_ids = prev_entry.get("job_ids") or []
        # bumped every attempt so _notify_resume_status can tell "still pending"
        # apart from "still pending, but from a brand new recheck"
        resume_seq = int(prev_entry.get("resume_seq", 0)) + 1

        def job_id_cb(index, jid):
            """Record a freshly-submitted EBI job ID at its sequential index within the task."""
            if not _is_current_attempt(tid, gen):
                return
            ids = list(_run_status.load_status(wd, rn).get(tid, {}).get("job_ids") or [])
            while len(ids) <= index:
                ids.append(None)
            ids[index] = jid
            _run_status.update_task(wd, rn, tid, job_ids=ids)

        log = []
        _run_status.update_task(wd, rn, tid, status="running", log="", stage="",
                                started_at=time.time())
        reporter = make_status_reporter(wd, rn, tid, log)

        _live_change(tid, +1)
        try:
            result = runner(args, report=reporter, job_id_cb=job_id_cb, resume_job_ids=resume_job_ids)
            if not _is_current_attempt(tid, gen):
                # a newer re-run attempt has superseded this one — drop its result
                return
            ebi_status = result.get("ebi_status") if isinstance(result, dict) else None
            if ebi_status in ("pending", "expired"):
                # never leave the log ending on "Checking previously-submitted…"
                stage = _run_status.load_status(wd, rn).get(tid, {}).get("stage", "")
                _progress_report(reporter, resume_outcome_line(
                    ebi_status, result.get("detail"), resume_job_ids), stage=stage,
                    level="warning" if ebi_status == "expired" else "info")
            if ebi_status == "pending":
                _run_status.update_task(wd, rn, tid, status="queued",
                                        message=f"Still processing at EBI ({result.get('detail')}); "
                                                "click Check status to check again.",
                                        resume_note="pending", resume_seq=resume_seq)
            elif ebi_status == "expired":
                _run_status.update_task(wd, rn, tid, status="failed",
                                        message="EBI job expired or was not found — please re-run this task.",
                                        job_ids=[], resume_note="expired", resume_seq=resume_seq)
            elif output and not os.path.exists(output):
                # runner returned without raising but never wrote its output file —
                # treat as a failure rather than reporting a false "success"
                _run_status.update_task(wd, rn, tid, status="failed",
                                        message=f"Task completed without error but did not "
                                                f"produce its output file: {output}",
                                        resume_note=None, resume_seq=resume_seq)
            else:
                _progress_report(reporter, "Done.", stage="done")
                # only note a "resume" outcome when this attempt actually reattached
                # to a previously-submitted job, not on an ordinary fresh run
                note = "resumed" if resume_job_ids else None
                _run_status.update_task(wd, rn, tid, status="success", output=output,
                                        resume_note=note, resume_seq=resume_seq)
        except Exception as exc:
            if not _is_current_attempt(tid, gen):
                return
            import traceback
            log.append(traceback.format_exc())
            _run_status.update_task(wd, rn, tid, status="failed", message=str(exc),
                                    log="\n".join(log), stage="failed",
                                    resume_note=None, resume_seq=resume_seq)
        finally:
            _live_change(tid, -1)

    # ── run-button state ───────────────────────────────────────────────────────

    @reactive.effect
    def _toggle_run():
        """Enable Run/Re-run All when JSON is loaded and no tasks are currently running."""
        has_json   = bool(shared_json.get())
        is_running = (run_all_tasks.status() == "running" or
                      run_single_task.status() == "running")
        # a restarted attempt runs outside both extended tasks; the status poll re-checks it
        _current_status()
        is_running = is_running or _any_live()
        # a precomputed run has nothing to execute
        disabled   = not has_json or is_running or db_mode.get()
        ui.update_action_button("run_analysis", disabled=disabled)
        ui.update_action_button("rerun_all",    disabled=disabled)

    # ── run header ─────────────────────────────────────────────────────────────

    @render.ui
    def json_upload_card():
        """Render the JSON upload card; collapsed and warning-free when a run is loaded."""
        return _json_upload_card(
            "upload_json", "ts-prog-json-body", "Upload run JSON",
            run_name.get() is not None,
        )

    @render.ui
    def run_header():
        """Show a one-line run summary when a JSON is loaded; nothing otherwise."""
        if run_name.get() is None:
            return ui.span()
        rn = run_name.get()
        wd = working_dir.get()
        n  = len(task_list.get())
        return ui.p(
            ui.tags.strong(rn or "(unnamed)"),
            f" · {wd or '—'} · {n} task{'s' if n != 1 else ''}",
            class_="run-header",
        )

    # ── concurrent task execution ──────────────────────────────────────────────

    @reactive.extended_task
    async def run_all_tasks(json_path, wd, rn, rerun_set):
        """Run all analysis tasks concurrently in a thread pool.

        Each task writes its status to the status file as it progresses
        so the polling UI can show live per-task updates.
        rerun_set is a frozenset of task IDs to re-run even if already complete.
        """
        with open(json_path) as f:
            j = json.load(f)
        _, tasks = parse_run(j)

        loop = asyncio.get_running_loop()

        # AFDB pre-step: must finish before any task starts so all analyses share
        # the same reference sequence (AF sequence replaces user .fa if a model is found)
        plddt_task = next(
            (t for t in tasks if t["analysis"] == "plddt" and not t["args"].get("pdb")),
            None,
        )
        if plddt_task:
            afdb_log = []
            _run_status.update_task(wd, rn, plddt_task["id"],
                                    status="running", stage="afdb_lookup")
            afdb_reporter = make_status_reporter(wd, rn, plddt_task["id"], afdb_log)
            await loop.run_in_executor(None, lambda: afdb_presearch(tasks, report=afdb_reporter))

        def _run_one_guarded(task):
            """Skip completed tasks unless explicitly in the rerun set."""
            entry = _run_status.load_status(wd, rn).get(task["id"], {})
            if _run_status.is_complete(entry, task["output"]) and task["id"] not in rerun_set:
                return
            _run_one(task, wd, rn)

        await asyncio.gather(*[
            loop.run_in_executor(None, _run_one_guarded, t) for t in tasks
        ])
        return "done"

    @reactive.extended_task
    async def run_single_task(json_path, wd, rn, task_ids):
        """Run specific tasks by ID unconditionally (no is_complete guard).

        Used for per-task reruns triggered while other tasks may still be running.
        """
        with open(json_path) as f:
            j = json.load(f)
        _, all_tasks = parse_run(j)
        tasks = [t for t in all_tasks if t["id"] in task_ids]
        loop = asyncio.get_running_loop()
        await asyncio.gather(*[
            loop.run_in_executor(None, _run_one, t, wd, rn) for t in tasks
        ])
        return "done"

    def _do_launch(rerun_set):
        """Shared launch logic for Run / Rerun All: stamp queued tasks, advance baseline, invoke runner."""
        wd, rn = working_dir.get(), run_name.get()
        if wd and rn:
            for t in task_list.get():
                if t["id"] in rerun_set:
                    # a re-run submits a new job; Run (empty rerun_set) still reattaches
                    _run_status.update_task(wd, rn, t["id"], status="queued", log="", stage="",
                                            job_ids=[])
        for t in task_list.get():
            try:
                _click_baseline[t["id"]] = input[f"rerun_{t['id']}"]() or 0
            except Exception:
                pass
        _baseline_tick.set(_baseline_tick.get() + 1)
        run_all_tasks.invoke(shared_json.get(), wd, rn, rerun_set)

    def _launch_single(task_ids):
        """Stamp tasks as queued, advance baseline, and invoke the single-task runner."""
        wd, rn = working_dir.get(), run_name.get()
        if not wd or not rn:
            return
        for t in task_list.get():
            if t["id"] in task_ids:
                _run_status.update_task(wd, rn, t["id"], status="queued", log="", stage="")
        for t in task_list.get():
            try:
                _click_baseline[t["id"]] = input[f"rerun_{t['id']}"]() or 0
            except Exception:
                pass
        _baseline_tick.set(_baseline_tick.get() + 1)
        run_single_task.invoke(shared_json.get(), wd, rn, frozenset(task_ids))

    # ── per-task rerun button handling ────────────────────────────────────────

    @reactive.effect
    def _sync_rerun_queue():
        """Detect per-task rerun clicks; restart running tasks immediately, else launch/queue."""
        _baseline_tick.get()      # re-evaluate after each launch resets the baseline
        tasks = task_list.get()   # re-evaluate when the task list changes
        newly_clicked = set()
        for t in tasks:
            tid = t["id"]
            try:
                clicks = input[f"rerun_{tid}"]() or 0
            except Exception:
                clicks = 0
            if clicks > _click_baseline.get(tid, 0):
                newly_clicked.add(tid)
            # always track the last value seen, including drops: loading another run
            # re-renders the accordion, the new buttons restart at 0, and a baseline
            # kept from the old buttons' higher count would swallow the next clicks
            _click_baseline[tid] = clicks

        if not newly_clicked:
            return

        # partition: tasks currently running are restarted immediately (their old,
        # still in-flight attempt is marked stale rather than waited out)
        wd, rn = working_dir.get(), run_name.get()
        status = _run_status.load_status(wd, rn) if (wd and rn) else {}
        currently_running = {tid for tid in newly_clicked
                             if status.get(tid, {}).get("status") == "running"
                             and _is_live(tid)}
        launch_now = newly_clicked - currently_running

        if currently_running:
            tasks_by_id = {t["id"]: t for t in tasks}
            loop = asyncio.get_event_loop()
            for tid in currently_running:
                _task_gen[tid] = _task_gen.get(tid, 0) + 1
                if wd and rn:
                    # clear job_ids so an EBI task resubmits a fresh job rather than
                    # reattaching to the one being abandoned
                    _run_status.update_task(wd, rn, tid, job_ids=[], status="queued",
                                            stage="", log="")
                gen = _task_gen[tid]
                task = tasks_by_id.get(tid)
                if task is not None and wd and rn:
                    asyncio.ensure_future(loop.run_in_executor(None, _run_one, task, wd, rn, gen))

        if launch_now and wd and rn:
            # Re-run means a new submission: forget the saved job so _run_one cannot reattach
            for tid in launch_now:
                _run_status.update_task(wd, rn, tid, job_ids=[])
        if launch_now:
            # launch immediately if the single-task runner is free; otherwise queue
            if run_single_task.status() != "running":
                _launch_single(launch_now)
            else:
                _pending_single.set(_pending_single.get() | frozenset(launch_now))

    # {tid: last Check status click count seen}; tracks drops like _click_baseline
    _check_seen = {}

    @reactive.effect
    def _sync_check_clicks():
        """Check status: reattach to the saved job once (no resubmission), or explain why not."""
        tasks = task_list.get()
        clicked = set()
        for t in tasks:
            if t.get("analysis") not in RESUMABLE:
                continue
            tid = t["id"]
            try:
                clicks = input[f"check_{tid}"]() or 0
            except Exception:
                clicks = 0
            if clicks > _check_seen.get(tid, 0):
                clicked.add(tid)
            _check_seen[tid] = clicks
        if not clicked:
            return
        wd, rn = working_dir.get(), run_name.get()
        if not wd or not rn:
            return
        status = _run_status.load_status(wd, rn)
        launch = set()
        # each clicked task: nothing to check, already being polled, or reattach now
        for tid in clicked:
            entry = status.get(tid, {})
            label = tid.rsplit("_", 1)[0]
            if _is_live(tid):
                ui.notification_show(f"{label}: already being checked in this session.",
                                     type="message", duration=5)
            elif entry.get("status") == "success":
                ui.notification_show(f"{label}: already finished; nothing to check.",
                                     type="message", duration=5)
            elif not any(entry.get("job_ids") or []):
                ui.notification_show(f"{label}: no submitted job to check; use Re-run to "
                                     "submit one.", type="warning", duration=6)
            else:
                launch.add(tid)
        if not launch:
            return
        if run_single_task.status() != "running":
            _launch_single(launch)
        else:
            _pending_single.set(_pending_single.get() | frozenset(launch))

    @reactive.effect
    def _flush_pending_single():
        """Launch queued single-task reruns as soon as the runner is free and tasks finish."""
        pending = _pending_single.get()
        if not pending or run_single_task.status() == "running":
            return
        # _current_status already polls every 2 s while tasks are running
        status = _current_status()
        ready = {tid for tid in pending
                 if status.get(tid, {}).get("status") != "running"}
        if not ready:
            return
        _pending_single.set(pending - ready)
        _launch_single(ready)

    # plain mutable guard — avoids re-signaling on the same completion
    _completion_count = [0]
    _completion_notified_all    = [False]
    _completion_notified_single = [False]
    # set only when run_all_tasks actually finishes THIS session — auto-download
    # keys off this instead of the on-disk status file (see _auto_download)
    run_all_tasks_did_finish = [False]

    @reactive.effect
    def _on_tasks_complete():
        """Increment shared_results_trigger once when either runner finishes.

        Keyed off run_all_tasks/run_single_task.status() — these ExtendedTasks
        only move off their idle state when THIS session actually invoked them,
        unlike the on-disk status file (which loading an already-finished run
        also makes look "complete"). See auto-download below for why that
        distinction matters.
        """
        all_status    = run_all_tasks.status()
        single_status = run_single_task.status()

        if all_status == "running":
            _completion_notified_all[0] = False
        elif all_status == "success" and not _completion_notified_all[0]:
            _completion_notified_all[0] = True
            _completion_count[0] += 1
            shared_results_trigger.set(_completion_count[0])
            if input.auto_download():
                run_all_tasks_did_finish[0] = True

        if single_status == "running":
            _completion_notified_single[0] = False
        elif single_status == "success" and not _completion_notified_single[0]:
            _completion_notified_single[0] = True
            _completion_count[0] += 1
            shared_results_trigger.set(_completion_count[0])

    # (run, task, start time) keys that have already caused a results-refresh bump — avoids
    # re-bumping on every 2 s poll. The start time keeps a re-exported precomputed run (whose
    # task ids never change) from being mistaken for one already shown.
    _refreshed_success_ids = set()
    # precomputed-run tasks seen unfinished in this session: only these advance to Results,
    # so opening an already-finished run does not jump tabs
    _db_seen_unfinished = set()

    @reactive.effect
    def _bump_results_on_task_success():
        """Refresh the Results tab as each task finishes, not just once the whole batch does.

        run_all_tasks/run_single_task only report "success" once every task inside
        them has finished, so a long-running task would otherwise hold back the
        Results view for everything else that already completed. Piggyback on the
        2 s status poll instead and bump shared_results_trigger the moment any
        individual task's on-disk status flips to success/failed. A precomputed run's
        Analyses task also opens the Results tab, since no runner is there to do it.
        """
        status = _current_status()
        run = (working_dir.get(), run_name.get())
        keyed = {tid: (run, tid, entry.get("started_at")) for tid, entry in status.items()}
        for tid, entry in status.items():
            if entry.get("status") not in ("success", "failed"):
                _db_seen_unfinished.add(keyed[tid])
        newly_done = {tid for tid, entry in status.items()
                      if entry.get("status") in ("success", "failed")
                      and keyed[tid] not in _refreshed_success_ids}
        if not newly_done:
            return
        _refreshed_success_ids.update(keyed[tid] for tid in newly_done)
        _completion_count[0] += 1
        shared_results_trigger.set(_completion_count[0])
        # a precomputed load waits for BOTH db tasks before jumping to Results: the reagents
        # export lands seconds after the analyses, and arriving early shows an empty Reagents
        # tab. Reagents may legitimately fail, so only the analyses must have succeeded
        db_present = [t for t in DB_TASKS if t in status]
        db_finished = all(status[t].get("status") in ("success", "failed") for t in db_present)
        if (db_mode.get() and db_present and db_finished
                and newly_done & set(db_present)
                and status.get("Analyses_db", {}).get("status") == "success"
                and any(k[1] in DB_TASKS and k[0] == run for k in _db_seen_unfinished)):
            ui.update_navset("main_tabs", selected="results", session=session.root_scope())

    # task ids already warned about running long — avoids renotifying every 2 s poll
    _long_running_warned = set()
    _LONG_RUNNING_THRESHOLD = 300  # 5 minutes; the Shiny server can time out on long jobs

    @reactive.effect
    def _warn_long_running():
        """Warn once per task if it's been running past the timeout-risk threshold."""
        status = _current_status()
        for tid, entry in status.items():
            if entry.get("status") != "running":
                continue
            started_at = entry.get("started_at")
            key = (tid, started_at)
            if not started_at or key in _long_running_warned:
                continue
            if time.time() - started_at < _LONG_RUNNING_THRESHOLD:
                continue
            _long_running_warned.add(key)
            label = tid.rsplit("_", 1)[0]
            minutes = _LONG_RUNNING_THRESHOLD / 60
            minutes_str = f"{minutes:g}"
            ui.notification_show(
                f"{label} has been running for over {minutes_str} minute"
                f"{'s' if minutes != 1 else ''} — consider downloading current results "
                "in case the session times out.",
                type="warning", duration=10,
            )

    @reactive.effect
    def _notify_resume_status():
        """Toast the outcome of an EBI resume check: still running or expired.

        _run_one() stamps resume_note + resume_seq once per (re)launch attempt;
        comparing resume_seq against the last one we've shown lets a task get
        renotified on every new attempt without re-firing on every 2 s status poll.
        A "resumed" note (existing result reused) is intentionally silent.
        """
        status = _current_status()
        for tid, entry in status.items():
            note = entry.get("resume_note")
            seq  = entry.get("resume_seq")
            if not note or seq is None or _resume_seq_seen.get(tid) == seq:
                continue
            _resume_seq_seen[tid] = seq
            label = tid.rsplit("_", 1)[0]
            if note == "pending":
                ui.notification_show(f"{label}: still running at EBI — click Check status later.",
                                     type="message", duration=6)
            elif note == "expired":
                ui.notification_show(f"{label}: no results at EBI (job expired or was not "
                                     "found) — please re-run this task.",
                                     type="warning", duration=8)

    @reactive.effect
    @reactive.event(shared_results_trigger)
    async def _auto_download():
        """Trigger a browser download once run_all_tasks actually finishes THIS session.

        Piggybacks on shared_results_trigger (bumped by _on_tasks_complete) purely
        to get re-invalidated at the right moment; run_all_tasks_did_finish is the
        actual gate. Must NOT key off the on-disk status file / task_list: those
        reflect whatever run got loaded, so simply opening an already-completed
        run (from Progress OR Results — they share shared_json) would look
        "finished" and fire a spurious download before Shiny has even bound the
        download link's real href.
        """
        if not run_all_tasks_did_finish[0]:
            return
        run_all_tasks_did_finish[0] = False
        await session.send_custom_message("tagsites_trigger_download", {})
        wd, rn = working_dir.get(), run_name.get()
        status = _run_status.load_status(wd, rn) if (wd and rn) else {}
        any_failed = any(e.get("status") == "failed" for e in status.values())
        if not any_failed:
            ui.update_navset("main_tabs", selected="results", session=session.root_scope())

    @reactive.effect
    @reactive.event(input.run_analysis)
    def _launch():
        """Launch all tasks via the batch runner."""
        _do_launch(frozenset())

    @reactive.effect
    @reactive.event(input.rerun_all)
    def _launch_all():
        """Re-run every task unconditionally."""
        _do_launch(frozenset(t["id"] for t in task_list.get()))

    if shared_autostart is not None:
        @reactive.effect
        @reactive.event(shared_autostart)
        async def _auto_launch():
            """Auto-start all tasks after Setup's Save and Run triggers this bump."""
            # working_dir/run_name are reactive.Values left over from whatever run
            # was loaded before — they can be non-empty from a *prior* run, so
            # truthiness alone isn't enough. Wait until _parse_json has actually
            # caught up to the current shared_json path before trusting them.
            target = shared_json.get()
            for _ in range(50):
                if target and _parsed_path.get() == target:
                    break
                await asyncio.sleep(0.1)
            if target and _parsed_path.get() == target and working_dir.get() and run_name.get():
                _do_launch(frozenset())

    # ── live status polling ────────────────────────────────────────────────────

    @reactive.calc
    def _current_status():
        """Re-read the status file; auto-refreshes every 2 s while any tasks are running."""
        if (run_all_tasks.status() == "running" or
                run_single_task.status() == "running" or _any_live()):
            reactive.invalidate_later(2)
        wd, rn = working_dir.get(), run_name.get()
        if not wd or not rn:
            return {}
        status = _run_status.load_status(wd, rn)
        # also poll while tasks are "queued": covers the race between stamp and run
        if any(e.get("status") == "queued" for e in status.values()):
            reactive.invalidate_later(2)
        # a precomputed run is written by a background thread, not by the runners above
        if db_mode.get() and any(status.get(t, {}).get("status") not in ("success", "failed")
                                 for t in DB_TASKS):
            reactive.invalidate_later(2)
        return status

    # ── task accordion ─────────────────────────────────────────────────────────
    #
    # Two-step render to prevent the 2-second status poll from collapsing open
    # panels:
    #   1. task_cards — builds the accordion DOM; fires only when task_list
    #      changes (new JSON loaded), so open/closed state is never reset.
    #   2. _update_status_badges — fires every poll cycle and surgically updates
    #      each panel's title and body via update_accordion_panel, leaving the
    #      open/closed state untouched.

    _ACCORDION_ID = "task_accordion"

    @render.ui
    @reactive.event(task_list, global_block)
    def task_cards():
        """Render accordion skeleton; re-renders only when the task list changes."""
        tasks = task_list.get()
        gb    = global_block.get()

        if not tasks:
            return ui.span()

        # read status directly (not via reactive calc) to avoid a polling dependency
        wd, rn = working_dir.get(), run_name.get()
        status = _run_status.load_status(wd, rn) if (wd and rn) else {}

        panels = []
        for t in tasks:
            tid   = t["id"]
            label = tid.rsplit("_", 1)[0]
            entry = status.get(tid, {})
            state = status_label(entry)
            stage = entry.get("stage", "")
            panels.append(
                ui.accordion_panel(
                    ui.span(label,
                            ui.tags.span(t["analysis"], class_="task-type-badge"),
                            _status_badge(state),
                            _stage_chip(stage)),
                    _build_body(t, gb, entry),
                    value=tid,
                )
            )

        return ui.div(
            ui.p("Each panel shows live job status; expand to see parameters.",
                 class_="section-hint"),
            ui.accordion(*panels, open=False, multiple=True,
                         class_="task-accordion", id=_ACCORDION_ID),
        )

    @reactive.effect
    async def _update_status_badges():
        """Update accordion titles + push log text in-place (no body re-render)."""
        tasks   = task_list.get()
        status  = _current_status()   # provides the 2 s invalidation while running
        pending = _pending_single.get()
        log_updates = []
        for t in tasks:
            tid   = t["id"]
            label = tid.rsplit("_", 1)[0]
            entry = status.get(tid, {})
            # show "queued" badge for tasks waiting to be relaunched
            state = "queued" if tid in pending else status_label(entry)
            stage = entry.get("stage", "")
            # update title only — omitting body preserves textarea scroll/size
            ui.update_accordion_panel(
                _ACCORDION_ID, tid,
                title=ui.span(label,
                              ui.tags.span(t["analysis"], class_="task-type-badge"),
                              _status_badge(state),
                              _stage_chip(stage)),
            )
            log_updates.append({"id": f"task-log-{tid}", "log": entry.get("log", "")})
        # push all log updates to JS in one message
        await session.send_custom_message("tagsites_update_logs", {"updates": log_updates})

    # ── download completed results ─────────────────────────────────────────────

    @render.download_button(filename=lambda: f"{run_name.get() or 'results'}.zip")
    def download_results():
        """Produce a complete portable bundle (run JSON + all outputs + companions)."""
        json_path = shared_json.get()
        if json_path and os.path.exists(json_path):
            yield make_bundle(json_path)
        else:
            yield b""
