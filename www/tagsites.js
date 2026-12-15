/**
 * tagsites.js — client-side logic for the Results page
 *
 * Native canvas multi-panel plot, top to bottom: line tracks (continuous scores),
 * feature annotations, isoforms (one row per isoform, hidden when <= 1), score
 * heatmap, and sequence strip. All panes share one x-axis with drag-to-zoom, pan,
 * scroll zoom, hover tooltips, and a clickable legend. The line/annotations/isoform
 * panes are content-driven with minimum heights; the score row and sequence strip
 * are fixed height.
 *
 * Display hierarchy (sequence strip) by cell width:
 *   ≥ 9px  → bold ClustalX-colored letter (white when committed)
 *   < 9px  → filled ClustalX color box (committed override with green)
 *
 * Click/dblclick behavior:
 *   click anywhere in data area  → add residue to committed sites (residue_click)
 *   dblclick in plot panels      → reset zoom to full range
 *   dblclick on an isoform row   → hide that isoform (query row: no-op); undo with
 *                                  "Show all isoforms" in the Advanced pane
 *   click on 3D structure        → add residue to committed sites (struct_click)
 */

(function () {
  "use strict";

  /* ── Module state ──────────────────────────────────────────────────────────── */

  var viewer = null;
  var viewerObserver = null;   // keeps the WebGL canvas sized to its container
  var seqArray = [];
  var inputNames = {};
  var committedSet = new Set();
  var perResidueColors = [];
  var sidechainResidues = [];   // residue numbers shown with sidechains (Sites scheme)
  var currentBg = "transparent";

  // Plot data (sent from Python via tagsites_set_plot)
  var lineTracks    = [];   // [{name, color, values[]}]  values[i] = score at pos i+1, null = NaN
  var rangeFeatures = [];   // [{source, start, stop, desc, color, row, label}]
  var featureRows = [];     // [{id, label, tools: [{label, version}]}] bottom-up, rows with data
  var hiddenTracks  = new Set();
  var plotTitle     = "";
  var plotYMax      = 1.0;  // fixed y ceiling for the line panel
  var legendHitBoxes = [];  // [{name, x0, y0, x1, y1}] — rebuilt on each render

  // Isoform pane (see utils/results.py build_plot_payload / _build_isoform_pane)
  var isoIsoforms     = [];  // [{label, accession, isQuery, present, skipped, inserts, domains}]

  // isoform label plus its UniProt accession, when known and not already the label itself
  function isoLabelWithAcc(iso) {
    return iso.label + (iso.accession && iso.accession !== iso.label ? " (" + iso.accession + ")" : "");
  }
  var isoExonBoundaries = [];  // [pos, ...] — reserved for future genewise integration; empty today
  var isoHidden        = 0;   // number of isoforms hidden via the Advanced Show boxes
  var isoHitBoxes      = [];  // [{isoIdx, x, y, r}] — insert-marker hit targets, rebuilt on each render

  // Tag-site score heatmap row (see utils/scoring.py, issue #32)
  var scoreTrack = [];   // scoreTrack[i] = int score at pos i+1, null = no data
  var scoreFlags = [];   // scoreFlags[i] = [failed-criterion labels] at pos i+1
  var scoreMasked = [];       // scoreMasked[i] = true if pos i+1 is masked outright (issue #38)
  var scoreMaskReasons = [];  // scoreMaskReasons[i] = [mask-criterion labels] at pos i+1
  var scoreMax   = 1;    // normalization ceiling for the white→green fill
  var MASKED_HEX = "#d9b3b3";  // must match modules.results_server._MASKED_HEX
  var suggestedSites = [];  // positions picked by "Add suggested" — marked with * above the heatmap
  var suggestedRegions = [];  // [start, stop] of the score-equivalent span each site came from
  var terminusSites = {};   // {"N": pos, "C": pos} for the offered termini, coloured by end
  // an end is its own kind of site, not one region among many, so it gets its own colour
  var SITE_GREEN = "#28a745", NTERM_BLUE = "#0d6efd", CTERM_RED = "#dc3545";

  // "#rrggbb" as an rgba() string, for the translucent bar behind a marker
  function hexAlpha(hex, a) {
    var n = parseInt(hex.slice(1), 16);
    return "rgba(" + ((n >> 16) & 255) + "," + ((n >> 8) & 255) + "," + (n & 255) + "," + a + ")";
  }

  // colour of the marker at a position: blue at the N end, red at the C end, else green
  function siteColor(pos) {
    if (terminusSites.N === pos) return NTERM_BLUE;
    if (terminusSites.C === pos) return CTERM_RED;
    return SITE_GREEN;
  }

  // Zoom/pan state — null means full range
  var currentRange = null;
  var dragState    = null;  // {startX, lastX, mode, startR0, startR1}
  var wasDrag      = false;
  var dragMode     = "zoom";  // "zoom" or "pan" — toggled by toolbar buttons

  /* ── Layout constants (CSS px, drawn in DPR-scaled ctx) ───────────────────── */

  var LEFT_GUTTER  = 72;   // y-axis labels
  var RIGHT_GUTTER = 14;
  var TOP_GUTTER   = 6;    // top margin
  var SCORE_FILL_H = 24;   // score heatmap bar height (excludes marker margin)
  var SEQ_TICK_H   = 16;   // axis-number row above the sequence letters
  var SEQ_MARK_H   = 8;    // top margin reserved for committed-site triangle markers
  var SEQ_H        = SEQ_MARK_H + SCORE_FILL_H + SEQ_TICK_H;   // markers + letters (= score bar height) + axis numbers
  var SCORE_MARK_H = 8;    // top margin reserved for suggested-site triangle markers
  var SCORE_H      = SCORE_FILL_H + SCORE_MARK_H;   // total row height (fill + marker margin)
  var LEGEND_ROW_H = 22;   // one legend row; the band wraps to as many rows as it needs
  var LEGEND_FONT  = "12px sans-serif";
  var PANEL_GAP    = 8;    // gap between panels

  // The line, annotations, and isoform panes are content-driven and scale with the window:
  // each sizing knob runs from a compact value (small laptop) to a full value (large monitor),
  // interpolated by one shared factor. Legend/score/sequence rows and pane titles stay fixed.
  var PANE_SIZES = {
    lineMin:   { lo: 60, hi: 80 },   // line panel minimum (continuous tracks)
    lineTrack: { lo: 24, hi: 40 },   // notional per-track height of the line panel
    featMin:   { lo: 96, hi: 120 },  // annotations panel minimum (range features)
    featRow:   { lo: 32, hi: 42 },   // per-active-row height inside the annotations panel
    isoRow:    { lo: 18, hi: 26 },   // per-isoform row height inside the isoform pane
  };
  var MAX_PLOT_H   = 760;  // tallest the canvas grows; extra over the full layout goes to the line panel
  var WINDOW_MARGIN = 12;  // space kept free below the sites row when fitting to the window
  var ISO_PAD      = 8;    // top+bottom padding inside the isoform pane
  var PANE_LABEL_H = 18;   // space reserved above each dynamic pane for its title

  /* ── ClustalX residue text colors ──────────────────────────────────────────── */

  const CLUSTALX_COLORS = {
    A: "#33a02c", I: "#33a02c", L: "#33a02c", M: "#33a02c", V: "#33a02c",
    F: "#e07b00", Y: "#e07b00", W: "#e07b00",
    H: "#1f4fcc", K: "#1f4fcc", R: "#1f4fcc",
    D: "#cc2222", E: "#cc2222",
    S: "#9900cc", T: "#9900cc",
    N: "#008888", Q: "#008888",
    G: "#7a6000", P: "#7a6000", C: "#7a6000",
  };

  /* ── Helpers ───────────────────────────────────────────────────────────────── */

  function shinySet(inputId, value) {
    if (window.Shiny && window.Shiny.setInputValue) {
      Shiny.setInputValue(inputId, value, { priority: "event" });
    }
  }

  // Wrap a residue position in a fresh array so re-clicking the SAME position
  // still invalidates server-side: py-shiny's reactive Value skips updates
  // when the new value `is` the old one, and CPython caches small ints, so a
  // bare repeated int silently fails to re-trigger the click handler.
  function shinySetPos(inputId, pos) {
    shinySet(inputId, [pos]);
  }

  // Full x-range: [0.5, n+0.5] where n = sequence length.
  function fullRange() {
    var n = seqArray.length || 1;
    return [0.5, n + 0.5];
  }

  // Currently visible x-range (null → full range).
  function getXRange() {
    return currentRange || fullRange();
  }

  // Clamp [r0,r1] so r0 ≥ 0.5 and r1 ≤ n+0.5, preserving the span (pan stops at edge).
  // Also enforces a minimum span of 1 residue.
  function clampRange(r0, r1) {
    var fr = fullRange();
    var MIN = fr[0], MAX = fr[1];
    var span = Math.max(r1 - r0, 1.0);
    span = Math.min(span, MAX - MIN);
    if (r0 < MIN) { r0 = MIN; r1 = MIN + span; }
    if (r1 > MAX) { r1 = MAX; r0 = MAX - span; }
    if (r0 < MIN) r0 = MIN;
    return [r0, r1];
  }

  // Return the canvas element and its CSS dimensions + data-area width.
  function getCanvasInfo() {
    var canvas = document.getElementById("ts_plot_div");
    if (!canvas) return null;
    var cssW = canvas.clientWidth;
    var cssH = canvas.clientHeight;
    if (cssW <= 0 || cssH <= 0) return null;
    var dataW = Math.max(cssW - LEFT_GUTTER - RIGHT_GUTTER, 1);
    return { canvas: canvas, cssW: cssW, cssH: cssH, dataW: dataW };
  }

  // Data position (1-based) → canvas CSS x.
  function posToX(pos, inf) {
    var r = getXRange();
    return LEFT_GUTTER + (pos - r[0]) / (r[1] - r[0]) * inf.dataW;
  }

  // Canvas CSS x → nearest data position, clamped to [1,n].
  function xToPos(x, inf) {
    var n = seqArray.length || 1;
    var r = getXRange();
    var p = Math.round(r[0] + (x - LEFT_GUTTER) / inf.dataW * (r[1] - r[0]));
    return Math.max(1, Math.min(n, p));
  }

  // True if x is inside the data area (right of left gutter, left of right margin).
  function inDataArea(x, inf) {
    return x >= LEFT_GUTTER && x <= inf.cssW - RIGHT_GUTTER;
  }

  // Smallest "nice" interval ≥ raw from a fixed set.
  function niceInterval(raw) {
    var steps = [1, 2, 5, 10, 25, 50, 100, 250, 500, 1000, 2500, 5000];
    for (var i = 0; i < steps.length; i++) {
      if (steps[i] >= raw) return steps[i];
    }
    return steps[steps.length - 1];
  }

  // Format a y-tick value compactly.
  function fmtVal(v) {
    if (!isFinite(v)) return "";
    if (Math.abs(v) >= 100) return v.toFixed(0);
    if (Math.abs(v) >= 1)   return v.toFixed(1);
    return v.toFixed(2);
  }

  // Range-feature rows that currently have data, bottom-up, as the server laid them out.
  function activeFeatRows() {
    return featureRows;
  }

  // Lay legend items out left to right, wrapping to a new row when one would overflow.
  // Returns {items: [{tr, x, row, w}], rows}; x is relative to the data area's left edge.
  var _legendMeasureCtx = null;
  function legendLayout(dataW) {
    if (!_legendMeasureCtx) _legendMeasureCtx = document.createElement("canvas").getContext("2d");
    var mctx = _legendMeasureCtx;
    mctx.font = LEGEND_FONT;
    var SWATCH_W = 14, GAP = 4, ITEM_PAD = 10, LEFT_PAD = 8;
    var x = LEFT_PAD, row = 0, items = [];
    lineTracks.forEach(function (tr) {
      var w = SWATCH_W + GAP + mctx.measureText(tr.name).width + ITEM_PAD;
      // wrap unless this item is already the first on its row
      if (x + w > dataW - LEFT_PAD && x > LEFT_PAD) { row += 1; x = LEFT_PAD; }
      items.push({ tr: tr, x: x, row: row, w: w });
      x += w;
    });
    return { items: items, rows: lineTracks.length ? row + 1 : 1 };
  }

  // Compute panel boundary + height positions (all in CSS px, top-down).
  //
  // The line, annotations, and isoform panes are content-driven with minimum heights;
  // the legend band, score row, and sequence strip stay fixed. If the canvas is taller
  // than the sum of natural heights, the line panel absorbs the extra space so the
  // canvas is never under-filled.
  // Dynamic pane heights at interpolation factor t (0 = compact, 1 = full).
  function paneHeights(t) {
    function k(name) { var s = PANE_SIZES[name]; return s.lo + t * (s.hi - s.lo); }
    var showIso = isoIsoforms.length > 1 || isoHidden > 0;
    return {
      lineH: Math.max(k("lineMin"), lineTracks.length * k("lineTrack")),
      featH: Math.max(k("featMin"), activeFeatRows().length * k("featRow")),
      isoH:  showIso ? isoIsoforms.length * k("isoRow") + ISO_PAD : 0,
    };
  }

  // Fixed (non-scaling) height: margins, pane titles, legend, score, sequence, gaps.
  function fixedPlotHeight(legendH, hasIso) {
    // 5 gaps: line→legend, legend→feat, feat→iso (if present), iso/feat→score, score→seq
    var nGaps = hasIso ? 5 : 4;
    // each dynamic pane (line/feat/iso) reserves PANE_LABEL_H above it for its title
    var nLabels = 2 + (hasIso ? 1 : 0);
    return TOP_GUTTER + PANE_LABEL_H * nLabels + legendH + SCORE_H + SEQ_H + PANEL_GAP * nGaps;
  }

  // Natural canvas heights at the compact (min) and full (base) pane sizes.
  function plotHeightBounds() {
    var canvasEl = document.getElementById("ts_plot_div");
    var cssW = canvasEl && canvasEl.clientWidth > 0 ? canvasEl.clientWidth : 800;
    var legendH = legendLayout(Math.max(cssW - LEFT_GUTTER - RIGHT_GUTTER, 1)).rows * LEGEND_ROW_H;
    var lo = paneHeights(0), hi = paneHeights(1);
    var fixed = fixedPlotHeight(legendH, lo.isoH > 0);
    return {
      min:  fixed + lo.lineH + lo.featH + lo.isoH,
      base: fixed + hi.lineH + hi.featH + hi.isoH,
    };
  }

  // Canvas height that fits plot + sites row in the window, clamped to [min, max].
  function targetPlotHeight(canvasEl) {
    var b = plotHeightBounds();
    var maxH = Math.max(b.base, MAX_PLOT_H);
    // hidden tab: no geometry to measure; the next visible render corrects it
    if (!canvasEl || canvasEl.offsetParent === null) return maxH;
    // page-relative top, so scrolling never changes the result
    var top = canvasEl.getBoundingClientRect().top + window.scrollY;
    var sitesRow = document.querySelector(".ts-sites-row");
    var below = sitesRow ? sitesRow.offsetHeight : 0;
    var avail = window.innerHeight - top - below - WINDOW_MARGIN;
    return Math.round(Math.min(Math.max(avail, b.min), maxH));
  }

  function getPanelLayout(cssH) {
    var canvasEl = document.getElementById("ts_plot_div");
    var cssW = canvasEl && canvasEl.clientWidth > 0 ? canvasEl.clientWidth : 800;
    var legend = legendLayout(Math.max(cssW - LEFT_GUTTER - RIGHT_GUTTER, 1));
    var legendH = legend.rows * LEGEND_ROW_H;
    var lo = paneHeights(0), hi = paneHeights(1);
    var fixed = fixedPlotHeight(legendH, lo.isoH > 0);
    var minTotal  = fixed + lo.lineH + lo.featH + lo.isoH;
    var baseTotal = fixed + hi.lineH + hi.featH + hi.isoH;
    // shared interpolation factor from the canvas height: compact at/below min, full at/above base
    var t = baseTotal > minTotal ? (cssH - minTotal) / (baseTotal - minTotal) : 1;
    t = Math.min(Math.max(t, 0), 1);
    var p = paneHeights(t);
    var lineH = p.lineH, featH = p.featH, isoH = p.isoH;

    var naturalTotal = fixed + lineH + featH + isoH;
    var slack = Math.max(cssH - naturalTotal, 0);
    lineH += slack;  // give any leftover canvas height to the line panel

    var lineLabelTop = TOP_GUTTER;
    var lineTop   = lineLabelTop + PANE_LABEL_H;
    var legendTop = lineTop + lineH + PANEL_GAP;
    var featLabelTop = legendTop + legendH + PANEL_GAP;
    var featTop   = featLabelTop + PANE_LABEL_H;
    var isoLabelTop = featTop + featH + PANEL_GAP;
    var isoTop    = isoH > 0 ? isoLabelTop + PANE_LABEL_H : isoLabelTop;
    var scoreTop  = isoTop + isoH + (isoH > 0 ? PANEL_GAP : 0);
    var seqTop    = scoreTop + SCORE_H + PANEL_GAP;
    return {
      lineLabelTop: lineLabelTop,
      lineTop:   lineTop,
      lineH:     lineH,
      legendTop: legendTop,
      legendH:   legendH,
      legend:    legend,
      featLabelTop: featLabelTop,
      featTop:   featTop,
      featH:     featH,
      isoLabelTop: isoLabelTop,
      isoTop:    isoTop,
      isoH:      isoH,
      scoreTop:  scoreTop,
      scoreH:    SCORE_H,
      seqTop:    seqTop,
      seqH:      SEQ_H,
      naturalTotal: naturalTotal,
    };
  }

  /* ── Core render ───────────────────────────────────────────────────────────── */

  // Draw every plot panel onto ctx (shared by the on-screen canvas and the SVG export).
  function drawPlotLayers(ctx, inf, layout) {
    drawLinePanel(ctx, inf, layout);
    drawLegendBand(ctx, inf, layout);
    drawFeaturePanel(ctx, inf, layout);
    drawIsoformPane(ctx, inf, layout);
    drawScoreHeatmap(ctx, inf, layout);
    drawSeqStrip(ctx, inf, layout);
    drawCommittedMarkers(ctx, inf, layout);
  }

  function render() {
    // set the canvas's CSS height to fit the window (between compact and full pane sizes)
    // before measuring; getPanelLayout then derives pane heights from that height.
    var canvasEl = document.getElementById("ts_plot_div");
    if (canvasEl) {
      canvasEl.style.height = targetPlotHeight(canvasEl) + "px";
    }

    var inf = getCanvasInfo();
    if (!inf) return;
    var canvas = inf.canvas;

    // resize backing store to match CSS size × DPR (only when size changes)
    var dpr = window.devicePixelRatio || 1;
    var bsW = Math.round(inf.cssW * dpr);
    var bsH = Math.round(inf.cssH * dpr);
    if (canvas.width !== bsW || canvas.height !== bsH) {
      canvas.width  = bsW;
      canvas.height = bsH;
    }

    var ctx = canvas.getContext("2d");
    ctx.save();
    ctx.scale(dpr, dpr);
    ctx.clearRect(0, 0, inf.cssW, inf.cssH);

    var layout = getPanelLayout(inf.cssH);
    drawPlotLayers(ctx, inf, layout);

    // drag-to-zoom rubber band overlaid on top
    if (dragState && wasDrag && dragState.mode === "zoom") {
      var rb0 = Math.min(dragState.startX, dragState.lastX);
      var rb1 = Math.max(dragState.startX, dragState.lastX);
      var rbTop  = layout.lineTop;
      var rbBot  = layout.seqTop + layout.seqH;
      ctx.fillStyle  = "rgba(100,149,237,0.13)";
      ctx.fillRect(rb0, rbTop, rb1 - rb0, rbBot - rbTop);
      ctx.strokeStyle = "rgba(100,149,237,0.65)";
      ctx.lineWidth   = 1;
      ctx.strokeRect(rb0, rbTop, rb1 - rb0, rbBot - rbTop);
    }

    ctx.restore();
  }

  // Downward-facing green triangle above each committed site, in the sequence strip's
  // reserved top margin — keeps selections visible even when the strip's per-residue
  // cells shrink below 1px, without the visual noise of a line spanning every panel.
  function drawCommittedMarkers(ctx, inf, layout) {
    if (committedSet.size === 0) return;
    var r = getXRange();
    var markTop = layout.seqTop, markH = SEQ_MARK_H;

    ctx.save();
    ctx.beginPath();
    ctx.rect(LEFT_GUTTER, markTop, inf.dataW, markH);
    ctx.clip();
    ctx.fillStyle = "#28a745";

    committedSet.forEach(function (pos) {
      if (pos < r[0] || pos > r[1]) return;
      var cx = posToX(pos, inf);
      var triW = 8, triH = markH - 1;
      ctx.beginPath();
      ctx.moveTo(cx - triW / 2, markTop);
      ctx.lineTo(cx + triW / 2, markTop);
      ctx.lineTo(cx, markTop + triH);
      ctx.closePath();
      ctx.fill();
    });

    ctx.restore();
  }

  /* ── Line panel (row 1: continuous per-position scores) ──────────────────── */

  function drawLinePanel(ctx, inf, layout) {
    var top = layout.lineTop, h = layout.lineH;

    // panel background + border
    ctx.fillStyle   = "#fff";
    ctx.fillRect(LEFT_GUTTER, top, inf.dataW, h);

    // y-axis label "Value" (vertical, in gutter)
    ctx.save();
    ctx.translate(11, top + h / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.font         = "13px sans-serif";
    ctx.textAlign    = "center";
    ctx.textBaseline = "middle";
    ctx.fillStyle    = "#666";
    ctx.fillText("Value", 0, 0);
    ctx.restore();

    // pane title, above the panel
    ctx.save();
    ctx.font         = "bold 13px sans-serif";
    ctx.fillStyle    = "#555";
    ctx.textAlign    = "left";
    ctx.textBaseline = "top";
    ctx.fillText("Conservation and structure", LEFT_GUTTER, layout.lineLabelTop);
    ctx.restore();

    if (lineTracks.length === 0) return;

    // y-axis is pinned to 0 at the bottom (scores are normalized to [0, 1])
    var yMin = 0;
    var yMax = plotYMax;
    if (yMin >= yMax) yMax = yMin + 1;
    var ySpan = yMax - yMin;

    // fixed tick set at quarter intervals, filtered to what's on-screen
    var yTicks = [0, 0.25, 0.5, 0.75, 1.0].filter(function (v) { return v <= yMax + 1e-9; });
    ctx.textAlign    = "right";
    ctx.textBaseline = "middle";
    ctx.font         = "12px sans-serif";
    ctx.fillStyle    = "#666";
    yTicks.forEach(function (yv) {
      var py = top + h - (yv - yMin) / ySpan * h;
      if (py < top || py > top + h) return;
      // faint grid
      ctx.strokeStyle = "#f0f0f0";
      ctx.lineWidth   = 1;
      ctx.beginPath();
      ctx.moveTo(LEFT_GUTTER, py);
      ctx.lineTo(LEFT_GUTTER + inf.dataW, py);
      ctx.stroke();
      // tick label
      ctx.fillText(fmtVal(yv), LEFT_GUTTER - 3, py);
    });

    // clip line traces to panel area
    ctx.save();
    ctx.beginPath();
    ctx.rect(LEFT_GUTTER, top, inf.dataW, h);
    ctx.clip();

    var r = getXRange();
    lineTracks.forEach(function (tr) {
      if (hiddenTracks.has(tr.name)) return;
      ctx.strokeStyle = tr.color;
      ctx.lineWidth   = 1.5;
      ctx.lineJoin    = "round";
      ctx.beginPath();
      var started = false;
      for (var i = 0; i < tr.values.length; i++) {
        var pos = i + 1;
        // skip positions far outside visible range (with 1-residue margin)
        if (pos < Math.floor(r[0]) - 1 || pos > Math.ceil(r[1]) + 1) { started = false; continue; }
        var v = tr.values[i];
        if (v === null || !isFinite(v)) { started = false; continue; }
        var px = posToX(pos, inf);
        var py = top + h - (v - yMin) / ySpan * h;
        if (!started) { ctx.moveTo(px, py); started = true; }
        else          { ctx.lineTo(px, py); }
      }
      ctx.stroke();
    });

    ctx.restore();  // remove clip
  }

  /* ── Feature panel (row 2: range annotations) ──────────────────────────────── */

  // Row order and labels come from the payload's featureRows (task_definitions.json
  // "sources", first entry = bottom row); nothing here names a source.

  function drawFeaturePanel(ctx, inf, layout) {
    var top = layout.featTop, h = layout.featH;

    // panel background + border
    ctx.fillStyle   = "#fafafa";
    ctx.fillRect(LEFT_GUTTER, top, inf.dataW, h);
    ctx.strokeStyle = "#d8d8d8";
    ctx.lineWidth   = 1;
    ctx.strokeRect(LEFT_GUTTER, top, inf.dataW, h);

    // pane title, above the panel
    ctx.save();
    ctx.font         = "bold 13px sans-serif";
    ctx.fillStyle    = "#555";
    ctx.textAlign    = "left";
    ctx.textBaseline = "top";
    ctx.fillText("Annotations", LEFT_GUTTER, layout.featLabelTop);
    ctx.restore();

    // only show rows that actually have data
    var activeRows = activeFeatRows();
    if (activeRows.length === 0) return;

    // assign evenly-spaced y positions within the panel
    var n = activeRows.length;
    var dynYPos = {};
    activeRows.forEach(function (row, idx) { dynYPos[row.id] = idx + 1; });
    // small half-row margin above/below the outermost rows instead of a full row's worth
    var dynYMin = 0.5, dynYMax = n + 0.5;
    var ySpan   = dynYMax - dynYMin;

    // row labels and subtle separators
    ctx.textAlign    = "right";
    ctx.textBaseline = "middle";
    ctx.font         = "12px sans-serif";
    ctx.fillStyle    = "#777";
    activeRows.forEach(function (row) {
      var py = top + h - (dynYPos[row.id] - dynYMin) / ySpan * h;
      ctx.strokeStyle = "#ebebeb";
      ctx.lineWidth   = 0.5;
      ctx.beginPath();
      ctx.moveTo(LEFT_GUTTER, py);
      ctx.lineTo(LEFT_GUTTER + inf.dataW, py);
      ctx.stroke();
      ctx.fillText(row.label, LEFT_GUTTER - 3, py);
    });

    var r     = getXRange();
    var bandH = Math.max(6, (h / ySpan) * 0.55);

    // clip feature rects to data area
    ctx.save();
    ctx.beginPath();
    ctx.rect(LEFT_GUTTER, top, inf.dataW, h);
    ctx.clip();

    rangeFeatures.forEach(function (feat) {
      var yv = dynYPos[feat.row];
      if (yv === undefined) return;
      if (feat.stop < r[0] || feat.start > r[1]) return;

      var x0 = posToX(feat.start - 0.5, inf);
      var x1 = posToX(feat.stop  + 0.5, inf);
      if (x1 <= x0 + 0.5) return;

      var py = top + h - (yv - dynYMin) / ySpan * h;

      ctx.globalAlpha = 0.78;
      ctx.fillStyle   = feat.color;
      ctx.fillRect(x0, py - bandH / 2, x1 - x0, bandH);
      ctx.globalAlpha = 1;
      ctx.strokeStyle = feat.color;
      ctx.lineWidth   = 0.5;
      ctx.strokeRect(x0, py - bandH / 2, x1 - x0, bandH);

      // inline label when rect is wide enough
      var w = x1 - x0;
      if (w > 28) {
        var label = feat.desc.length > 14 ? feat.desc.slice(0, 13) + "…" : feat.desc;
        var fsize = Math.min(10, Math.max(7, w * 0.12));
        ctx.font         = fsize + "px sans-serif";
        ctx.fillStyle    = "#fff";
        ctx.textAlign    = "center";
        ctx.textBaseline = "middle";
        ctx.fillText(label, (x0 + x1) / 2, py);
      }
    });

    ctx.restore();
  }

  /* ── Isoform pane (one row per isoform, longest first) ───────────────────────── */

  function drawIsoformPane(ctx, inf, layout) {
    isoHitBoxes = [];
    if (layout.isoH <= 0 || isoIsoforms.length === 0) return;

    var top = layout.isoTop, h = layout.isoH;

    ctx.fillStyle   = "#fafafa";
    ctx.fillRect(LEFT_GUTTER, top, inf.dataW, h);
    ctx.strokeStyle = "#d8d8d8";
    ctx.lineWidth   = 1;
    ctx.strokeRect(LEFT_GUTTER, top, inf.dataW, h);

    // pane title, above the panel
    ctx.save();
    ctx.font         = "bold 13px sans-serif";
    ctx.fillStyle    = "#555";
    ctx.textAlign    = "left";
    ctx.textBaseline = "top";
    ctx.fillText("Isoforms", LEFT_GUTTER, layout.isoLabelTop);
    if (isoHidden > 0) {
      var titleW = ctx.measureText("Isoforms").width;
      ctx.font      = "11px sans-serif";
      ctx.fillStyle = "#888";
      ctx.fillText("  · " + isoHidden + " hidden (use Show all isoforms in Advanced)",
                   LEFT_GUTTER + titleW, layout.isoLabelTop + 1);
    }
    ctx.restore();

    var n = isoIsoforms.length;
    var innerH = h - ISO_PAD;
    var rowH   = innerH / n;
    var r      = getXRange();

    // grey exon-boundary lines, drawn behind the isoform rows (reserved for future
    // genewise integration — exonBoundaries is empty until that work lands)
    ctx.save();
    ctx.beginPath();
    ctx.rect(LEFT_GUTTER, top, inf.dataW, h);
    ctx.clip();
    ctx.strokeStyle = "#ddd";
    ctx.lineWidth   = 1;
    isoExonBoundaries.forEach(function (pos) {
      if (pos < r[0] || pos > r[1]) return;
      var x = posToX(pos, inf);
      ctx.beginPath();
      ctx.moveTo(x, top + ISO_PAD / 2);
      ctx.lineTo(x, top + h - ISO_PAD / 2);
      ctx.stroke();
    });
    ctx.restore();

    ctx.save();
    ctx.beginPath();
    ctx.rect(LEFT_GUTTER, top, inf.dataW, h);
    ctx.clip();

    isoIsoforms.forEach(function (iso, idx) {
      var rowTop = top + ISO_PAD / 2 + idx * rowH;
      var rowMid = rowTop + rowH / 2;
      var barH   = Math.max(4, rowH * 0.55);

      // row label in the left gutter
      ctx.fillStyle    = iso.isQuery ? "#333" : "#888";
      ctx.font         = (iso.isQuery ? "bold " : "") + "11px sans-serif";
      ctx.textAlign    = "right";
      ctx.textBaseline = "middle";
      var label = iso.label.length > 12 ? iso.label.slice(0, 11) + "…" : iso.label;
      ctx.fillText(label, LEFT_GUTTER - 3, rowMid);

      // centerline under internal gaps only — i.e. "skipped" spans that fall strictly
      // between two present spans, not before the first or after the last (no line
      // is drawn for missing N-/C-terminal sequence, only for an internal deletion)
      var presentSpans = iso.present || [];
      if (presentSpans.length) {
        var firstPos = presentSpans[0][0];
        var lastPos  = presentSpans[presentSpans.length - 1][1];
        ctx.strokeStyle = "#ccc";
        ctx.lineWidth   = 1;
        (iso.skipped || []).forEach(function (span) {
          var start = span[0], stop = span[1];
          if (start <= firstPos || stop >= lastPos) return;  // N-/C-terminal, skip
          if (stop < r[0] || start > r[1]) return;
          var x0 = posToX(start - 0.5, inf);
          var x1 = posToX(stop + 0.5, inf);
          ctx.beginPath();
          ctx.moveTo(x0, rowMid);
          ctx.lineTo(x1, rowMid);
          ctx.stroke();
        });
      }

      // present spans: grey by default, colored only where they overlap a projected
      // Pfam domain (sub-segmented so the colored region matches the domain exactly)
      var GREY = "#bbbbbb";
      presentSpans.forEach(function (span) {
        var start = span[0], stop = span[1];
        if (stop < r[0] || start > r[1]) return;

        var domains = (iso.domains || [])
          .filter(function (d) { return d.stop >= start && d.start <= stop; })
          .map(function (d) { return {start: Math.max(d.start, start), stop: Math.min(d.stop, stop),
                                      color: d.color}; })
          .sort(function (a, b) { return a.start - b.start; });

        var segs = [];
        var cursor = start;
        domains.forEach(function (d) {
          if (d.start > cursor) segs.push({start: cursor, stop: d.start - 1, color: GREY});
          segs.push({start: d.start, stop: d.stop, color: d.color});
          cursor = d.stop + 1;
        });
        if (cursor <= stop) segs.push({start: cursor, stop: stop, color: GREY});

        segs.forEach(function (seg) {
          var x0 = posToX(seg.start - 0.5, inf);
          var x1 = posToX(seg.stop + 0.5, inf);
          if (x1 <= x0 + 0.5) return;
          ctx.globalAlpha = iso.isQuery ? 1.0 : 0.45;
          ctx.fillStyle    = seg.color;
          ctx.fillRect(x0, rowTop + (rowH - barH) / 2, x1 - x0, barH);
          ctx.globalAlpha = 1;
        });
      });

      // insertion markers: downward-pointing caret above the bar, with a matching
      // line on the bar itself marking the exact insertion site, hoverable
      var barTop    = rowTop + (rowH - barH) / 2;
      var barBottom = barTop + barH;
      (iso.inserts || []).forEach(function (ins) {
        if (ins.after < r[0] || ins.after > r[1]) return;
        var cx = posToX(ins.after + 0.5, inf);
        var triW = 9, triH = barH * 0.7 * 1.5;
        var triBottom = barTop + barH * 0.7, triTop = triBottom - triH;
        ctx.fillStyle = "#d84315";
        ctx.beginPath();
        ctx.moveTo(cx - triW / 2, triTop);
        ctx.lineTo(cx + triW / 2, triTop);
        ctx.lineTo(cx, triBottom);
        ctx.closePath();
        ctx.fill();

        ctx.strokeStyle = "#d84315";
        ctx.lineWidth   = 1.5;
        ctx.beginPath();
        ctx.moveTo(cx, barTop);
        ctx.lineTo(cx, barBottom);
        ctx.stroke();

        isoHitBoxes.push({isoIdx: idx, insert: ins, x0: cx - 4, x1: cx + 4,
                          y0: triTop, y1: barBottom});
      });
    });

    ctx.restore();
  }

  /* ── Legend band (between line panel and feature panel) ─────────────────────── */

  function drawLegendBand(ctx, inf, layout) {
    var top = layout.legendTop;
    var h   = layout.legendH;

    ctx.fillStyle = "#ffffff";
    ctx.fillRect(LEFT_GUTTER, top, inf.dataW, h);

    legendHitBoxes = [];
    if (lineTracks.length === 0) return;

    var SWATCH_W = 14, SWATCH_H = 3, GAP = 4;
    ctx.font         = LEGEND_FONT;
    ctx.textBaseline = "middle";
    ctx.textAlign    = "left";

    // positions come from legendLayout(), so the band height and the items always agree
    layout.legend.items.forEach(function (it) {
      var tr = it.tr;
      var cx = LEFT_GUTTER + it.x;
      var rowTop = top + it.row * LEGEND_ROW_H;
      var cy = rowTop + LEGEND_ROW_H / 2;

      var hidden = hiddenTracks.has(tr.name);
      ctx.globalAlpha = hidden ? 0.3 : 1.0;

      // swatch as a short colored stroke
      ctx.strokeStyle = tr.color;
      ctx.lineWidth   = SWATCH_H;
      ctx.beginPath();
      ctx.moveTo(cx, cy);
      ctx.lineTo(cx + SWATCH_W, cy);
      ctx.stroke();

      // track name
      ctx.fillStyle = "#333";
      ctx.fillText(tr.name, cx + SWATCH_W + GAP, cy);

      ctx.globalAlpha = 1;

      legendHitBoxes.push({ name: tr.name, x0: cx, y0: rowTop, x1: cx + it.w,
                            y1: rowTop + LEGEND_ROW_H });
    });
  }

  /* ── Tag-site score heatmap (white→green, sits directly above the seq strip) ── */

  function drawScoreHeatmap(ctx, inf, layout) {
    var markTop = layout.scoreTop, markH = SCORE_MARK_H;
    var top = markTop + markH, h = layout.scoreH - markH;

    ctx.fillStyle   = "#f8f8f8";
    ctx.fillRect(LEFT_GUTTER, top, inf.dataW, h);
    ctx.strokeStyle = "#d8d8d8";
    ctx.lineWidth   = 1;
    ctx.strokeRect(LEFT_GUTTER, top, inf.dataW, h);

    // row label in the left gutter, matching the sequence strip's style
    ctx.fillStyle    = "#777";
    ctx.font         = "12px sans-serif";
    ctx.textAlign    = "right";
    ctx.textBaseline = "middle";
    ctx.fillText("Score", LEFT_GUTTER - 6, top + h / 2);

    if (scoreTrack.length === 0) return;

    var r     = getXRange();
    var lo    = Math.max(1, Math.floor(r[0]));
    var hi    = Math.min(scoreTrack.length, Math.ceil(r[1]));

    ctx.save();
    ctx.beginPath();
    ctx.rect(LEFT_GUTTER, top, inf.dataW, h);
    ctx.clip();

    for (var pos = lo; pos <= hi; pos++) {
      var s = scoreTrack[pos - 1];
      if (s === null || s === undefined) continue;
      var x0 = posToX(pos - 0.5, inf);
      var x1 = posToX(pos + 0.5, inf);
      var w  = x1 - x0;
      // cells narrower than a pixel still paint a 1 px column; skipping them blanked the row
      // for long proteins in narrow windows
      ctx.fillStyle = scoreMasked[pos - 1] ? MASKED_HEX : scoreCmapHex(s / scoreMax);
      ctx.fillRect(x0, top + 1, w >= 1 ? w - 0.5 : 1, h - 2);
    }

    ctx.restore();

    // downward-facing triangle above each suggested site, in the reserved top margin, over a
    // translucent bar spanning the score-equivalent region the site was chosen from. Green
    // for an internal region, blue at the N terminus and red at the C terminus (see
    // siteColor): an end is offered on its own evidence rather than on the residue score
    if (suggestedSites.length) {
      ctx.save();
      ctx.beginPath();
      ctx.rect(LEFT_GUTTER, markTop, inf.dataW, markH);
      ctx.clip();
      for (var j = 0; j < suggestedRegions.length; j++) {
        var rg = suggestedRegions[j];
        if (rg[1] < lo || rg[0] > hi) continue;
        ctx.fillStyle = hexAlpha(siteColor(rg[0] === rg[1] ? rg[0] : -1), 0.25);
        var rx0 = posToX(rg[0] - 0.5, inf);
        var rx1 = posToX(rg[1] + 0.5, inf);
        // a width-1 region would otherwise vanish; keep every span visible as a thin bar
        ctx.fillRect(rx0, markTop, Math.max(rx1 - rx0, 2), markH);
      }
      // filled = committed, so reagents get built for it; outlined = an equally-scoring
      // alternative on offer. Clicking an outline commits that site and fills it in
      ctx.lineWidth = 1.5;
      for (var i = 0; i < suggestedSites.length; i++) {
        var sp = suggestedSites[i];
        if (sp < lo || sp > hi) continue;
        ctx.fillStyle = ctx.strokeStyle = siteColor(sp);
        var cx = posToX(sp, inf);
        var triW = 8, triH = markH - 1;
        ctx.beginPath();
        ctx.moveTo(cx - triW / 2, markTop);
        ctx.lineTo(cx + triW / 2, markTop);
        ctx.lineTo(cx, markTop + triH);
        ctx.closePath();
        if (committedSet.has(sp)) ctx.fill(); else ctx.stroke();
      }
      ctx.restore();
    }
  }

  // viridis colormap stops — must match utils.results._VIRIDIS so the heatmap
  // and structure coloring (utils.scoring.score_cmap_hex) agree
  var _SCORE_VIRIDIS = [
    [0.000, 68,  1,  84], [0.111, 72,  40, 120], [0.222, 62,  74, 137],
    [0.333, 49, 104, 142], [0.444, 38, 130, 142], [0.556, 31, 158, 137],
    [0.667, 53, 183, 121], [0.778, 110, 206,  88], [0.889, 181, 222,  43],
    [1.000, 253, 231,  37],
  ];

  function scoreCmapHex(frac) {
    frac = Math.max(0, Math.min(1, frac));
    var stops = _SCORE_VIRIDIS;
    for (var i = 0; i < stops.length - 1; i++) {
      var t0 = stops[i][0], t1 = stops[i + 1][0];
      if (frac <= t1) {
        var f = t1 > t0 ? (frac - t0) / (t1 - t0) : 0;
        var r = Math.round(stops[i][1] + f * (stops[i + 1][1] - stops[i][1]));
        var g = Math.round(stops[i][2] + f * (stops[i + 1][2] - stops[i][2]));
        var b = Math.round(stops[i][3] + f * (stops[i + 1][3] - stops[i][3]));
        return hexFromRgb(r, g, b);
      }
    }
    var last = stops[stops.length - 1];
    return hexFromRgb(last[1], last[2], last[3]);
  }

  function hexFromRgb(r, g, b) {
    function hx(v) { var s = v.toString(16); return s.length < 2 ? "0" + s : s; }
    return "#" + hx(r) + hx(g) + hx(b);
  }

  /* ── Sequence strip (row 3) ────────────────────────────────────────────────── */

  function drawSeqStrip(ctx, inf, layout) {
    var top      = layout.seqTop + SEQ_MARK_H, h = layout.seqH - SEQ_MARK_H;
    var TICK_H   = SEQ_TICK_H;
    var LETTER_H = h - TICK_H;
    var LETTER_THRESHOLD = 9;

    // strip background + border + separator between letters and ticks
    ctx.fillStyle   = "#f8f8f8";
    ctx.fillRect(LEFT_GUTTER, top, inf.dataW, h);
    ctx.strokeStyle = "#d8d8d8";
    ctx.lineWidth   = 1;
    ctx.beginPath();
    ctx.moveTo(LEFT_GUTTER, top + LETTER_H);
    ctx.lineTo(LEFT_GUTTER + inf.dataW, top + LETTER_H);
    ctx.stroke();

    // row label in the left gutter, matching the score row's style
    ctx.fillStyle    = "#777";
    ctx.font         = "12px sans-serif";
    ctx.textAlign    = "right";
    ctx.textBaseline = "middle";
    ctx.fillText("Sequence", LEFT_GUTTER - 6, top + LETTER_H / 2);

    if (seqArray.length === 0) return;

    var r     = getXRange();
    var cellW = inf.dataW / (r[1] - r[0]);
    var lo    = Math.max(1, Math.floor(r[0]));
    var hi    = Math.min(seqArray.length, Math.ceil(r[1]));

    // clip residue drawing to the data area so partially-visible edge residues don't bleed into gutters
    ctx.save();
    ctx.beginPath();
    ctx.rect(LEFT_GUTTER, top, inf.dataW, LETTER_H);
    ctx.clip();

    for (var pos = lo; pos <= hi; pos++) {
      var aa   = seqArray[pos - 1];
      var cx   = posToX(pos, inf);
      var x0   = posToX(pos - 0.5, inf);
      var x1   = posToX(pos + 0.5, inf);
      var w    = x1 - x0;

      var isCommitted = committedSet.has(pos);
      var baseColor   = CLUSTALX_COLORS[aa] || "#555555";

      if (cellW >= LETTER_THRESHOLD) {
        // letter mode
        var bgColor = isCommitted ? "#28a745" : "#ffffff";
        ctx.fillStyle = bgColor;
        ctx.fillRect(x0, top, w, LETTER_H);
        if (!isCommitted) {
          ctx.strokeStyle = "#e0e0e0";
          ctx.lineWidth   = 0.5;
          ctx.strokeRect(x0, top, w, LETTER_H);
        }
        var letterColor = isCommitted ? "#ffffff" : baseColor;
        var fontSize    = Math.min(14, Math.max(8, w * 0.75));
        ctx.fillStyle    = letterColor;
        ctx.font         = "bold " + fontSize + "px 'Courier New', monospace";
        ctx.textAlign    = "center";
        ctx.textBaseline = "middle";
        ctx.fillText(aa, cx, top + LETTER_H / 2);
      } else {
        // box mode
        var boxColor = isCommitted ? "#28a745" : baseColor;
        ctx.fillStyle = boxColor;
        ctx.fillRect(x0, top + 1, w >= 1 ? w - 0.5 : 1, LETTER_H - 2);
      }
    }

    ctx.restore();  // end residue clip

    // auto-spaced position ticks (labels ≥ 45px apart)
    var step = niceInterval(Math.ceil(45 / Math.max(cellW, 0.1)));
    ctx.fillStyle    = "#777";
    ctx.font         = "12px sans-serif";
    ctx.textAlign    = "center";
    ctx.textBaseline = "middle";
    var firstTick = Math.ceil(r[0] / step) * step;
    for (var t = firstTick; t <= r[1]; t += step) {
      if (t < 1 || t > seqArray.length) continue;
      var tx = posToX(t, inf);
      ctx.strokeStyle = "#bbb";
      ctx.lineWidth   = 1;
      ctx.beginPath();
      ctx.moveTo(tx, top + LETTER_H);
      ctx.lineTo(tx, top + LETTER_H + 4);
      ctx.stroke();
      ctx.fillText(String(t), tx, top + LETTER_H + TICK_H / 2 + 2);
    }
  }

  /* ── Legend (now drawn on canvas — buildLegend kept as no-op for safety) ─────── */

  function buildLegend() { /* legend is drawn in drawLegendBand(); nothing to do here */ }

  /* ── Tooltip ───────────────────────────────────────────────────────────────── */

  function ensureTooltip() {
    if (document.getElementById("ts-tooltip")) return;
    var wrap = document.getElementById("ts-plot-wrap");
    if (!wrap) return;
    var tip = document.createElement("div");
    tip.id = "ts-tooltip";
    wrap.appendChild(tip);
  }

  function showTooltip(x, y, lines) {
    var tip = document.getElementById("ts-tooltip");
    if (!tip) return;
    tip.textContent = lines.join("\n");
    // cap width so long text wraps (see #ts-tooltip css) instead of overflowing the plot
    var wrap = document.getElementById("ts-plot-wrap");
    var wrapW = wrap ? wrap.offsetWidth : 600;
    tip.style.maxWidth = Math.max(160, Math.min(380, wrapW - 16)) + "px";
    tip.style.display = "block";
    var tipW  = tip.offsetWidth || 140;
    var left  = x + 14;
    // flip left if near right edge, then clamp so it never leaves the plot on either side
    if (left + tipW > wrapW - 8) left = x - tipW - 10;
    left = Math.max(4, Math.min(left, wrapW - tipW - 4));
    tip.style.left = left + "px";
    tip.style.top  = (y + 4) + "px";
  }

  function hideTooltip() {
    var tip = document.getElementById("ts-tooltip");
    if (tip) tip.style.display = "none";
  }

  // Feature row whose label sits under (cx, cy) in the left gutter, else null.
  function featRowLabelAt(cx, cy, layout) {
    var rows = activeFeatRows();
    if (cx >= LEFT_GUTTER || !rows.length) return null;
    if (cy < layout.featTop || cy > layout.featTop + layout.featH) return null;
    // rows are evenly spaced bottom-up, as drawFeaturePanel lays them out
    var idx = Math.floor((layout.featTop + layout.featH - cy) / (layout.featH / rows.length));
    return rows[Math.max(0, Math.min(rows.length - 1, idx))];
  }

  // Tooltip lines for a row label: the tool behind it, with the version the run recorded.
  function featRowToolLines(row) {
    return (row.tools || []).map(function (t) {
      return "Tool: " + t.label + (t.version ? "\nVersion: " + t.version : "");
    });
  }

  function updateTooltip(e) {
    if (seqArray.length === 0 && lineTracks.length === 0) { hideTooltip(); return; }
    var canvas = document.getElementById("ts_plot_div");
    if (!canvas) return;
    var rect = canvas.getBoundingClientRect();
    var cx   = e.clientX - rect.left;
    var cy   = e.clientY - rect.top;
    var inf  = getCanvasInfo();
    // tool information shows only over a feature row's label
    if (inf) {
      var labelRow = featRowLabelAt(cx, cy, getPanelLayout(inf.cssH));
      if (labelRow) { showTooltip(cx, cy, featRowToolLines(labelRow)); return; }
    }
    if (!inf || !inDataArea(cx, inf)) { hideTooltip(); return; }

    var pos    = xToPos(cx, inf);
    var layout = getPanelLayout(inf.cssH);

    // no tooltip over the legend band
    if (cy >= layout.legendTop && cy <= layout.legendTop + layout.legendH) { hideTooltip(); return; }

    var lines  = ["Position: " + pos];

    // show track values when hovering the line panel
    if (cy >= layout.lineTop && cy <= layout.lineTop + layout.lineH) {
      lineTracks.forEach(function (tr) {
        if (hiddenTracks.has(tr.name)) return;
        var v = tr.values[pos - 1];
        if (v !== null && isFinite(v)) lines.push(tr.name + ": " + v.toFixed(3));
      });
    }

    // show feature info when hovering the feature panel
    if (cy >= layout.featTop && cy <= layout.featTop + layout.featH) {
      rangeFeatures.forEach(function (feat) {
        if (pos >= feat.start && pos <= feat.stop) {
          // single-residue features (sites, each bonded cysteine) show one position
          var where = feat.start === feat.stop ? feat.start : feat.start + "–" + feat.stop;
          lines.push((feat.label || feat.source) + ": " + feat.desc + " (" + where + ")");
        }
      });
    }

    // show isoform info when hovering the isoform pane
    if (layout.isoH > 0 && cy >= layout.isoTop && cy <= layout.isoTop + layout.isoH) {
      // insertion markers take priority — they're a point feature, not a span
      var hitInsert = isoHitBoxes.find(function (box) {
        return cx >= box.x0 && cx <= box.x1 && cy >= box.y0 && cy <= box.y1;
      });
      if (hitInsert) {
        var isoLabel = isoLabelWithAcc(isoIsoforms[hitInsert.isoIdx]);
        lines = ["+" + hitInsert.insert.length + " aa insert after " + hitInsert.insert.after +
                 " — " + isoLabel];
      } else {
        var n = isoIsoforms.length;
        var innerH = layout.isoH - ISO_PAD;
        var rowH   = innerH / n;
        var rowIdx = Math.floor((cy - layout.isoTop - ISO_PAD / 2) / rowH);
        var iso    = isoIsoforms[rowIdx];
        if (iso) {
          var isoLbl = isoLabelWithAcc(iso);
          var inPresent = (iso.present || []).some(function (s) { return pos >= s[0] && pos <= s[1]; });
          if (inPresent) {
            var domain = (iso.domains || []).find(function (d) { return pos >= d.start && pos <= d.stop; });
            lines = [isoLbl + (domain ? " — Pfam: " + domain.desc + " (" + domain.start +
                     "–" + domain.stop + ")" : " — present")];
          } else {
            var skip = (iso.skipped || []).find(function (s) { return pos >= s[0] && pos <= s[1]; });
            if (skip) lines = [isoLbl + " — absent (" + skip[0] + "–" + skip[1] + ")"];
          }
          if (lines.length) lines.push(iso.isQuery ? "query isoform can't be hidden" : "double-click to hide");
        }
      }
    }

    // show tag-site score + failed-criterion flags when hovering the score row
    if (cy >= layout.scoreTop && cy <= layout.scoreTop + layout.scoreH) {
      var s = scoreTrack[pos - 1];
      if (s !== null && s !== undefined) {
        var aa = seqArray[pos - 1] || "";
        if (scoreMasked[pos - 1]) {
          var reasons = scoreMaskReasons[pos - 1] || [];
          lines = [aa + pos + ": masked" + (reasons.length ? " [" + reasons.join(", ") + "]" : "")];
        } else {
          var flags = scoreFlags[pos - 1] || [];
          lines = [aa + pos + ": " + s + (flags.length ? " [" + flags.join(", ") + "]" : "")];
        }
      }
    }

    showTooltip(cx, cy, lines);
  }

  /* ── Canvas interactions: zoom, pan, click, dblclick ──────────────────────── */

  function initCanvasInteractions(canvas) {

    // ── Drag tracked on document so it survives the mouse leaving the canvas ────
    // Private handler refs so we can remove them exactly.
    var _onDragMove = null;
    var _onDragUp   = null;

    canvas.addEventListener("mousedown", function (e) {
      if (e.button !== 0 && e.button !== 1) return;
      var rect = canvas.getBoundingClientRect();
      var cx   = e.clientX - rect.left;
      var r    = getXRange();
      wasDrag   = false;
      dragState = {
        startX:  cx,
        lastX:   cx,
        mode:    (e.shiftKey || e.button === 1) ? "pan" : dragMode,
        startR0: r[0],
        startR1: r[1],
      };
      e.preventDefault();

      _onDragMove = function (ev) {
        var rect2 = canvas.getBoundingClientRect();
        var mx    = ev.clientX - rect2.left;
        if (Math.abs(mx - dragState.startX) > 4) wasDrag = true;
        dragState.lastX = mx;
        if (wasDrag && dragState.mode === "pan") {
          var inf  = getCanvasInfo();
          if (inf) {
            var span   = dragState.startR1 - dragState.startR0;
            var dataDx = (dragState.startX - mx) / inf.dataW * span;
            currentRange = clampRange(dragState.startR0 + dataDx, dragState.startR1 + dataDx);
          }
        }
        if (wasDrag) render();
      };

      _onDragUp = function (ev) {
        document.removeEventListener("mousemove", _onDragMove);
        document.removeEventListener("mouseup",   _onDragUp);
        if (wasDrag && dragState && dragState.mode === "zoom") {
          var rect2 = canvas.getBoundingClientRect();
          var mx    = ev.clientX - rect2.left;
          var x0    = Math.min(dragState.startX, mx);
          var x1    = Math.max(dragState.startX, mx);
          var inf   = getCanvasInfo();
          if (inf && x1 - x0 > 4) {
            var r2   = getXRange();
            currentRange = clampRange(
              r2[0] + (x0 - LEFT_GUTTER) / inf.dataW * (r2[1] - r2[0]),
              r2[0] + (x1 - LEFT_GUTTER) / inf.dataW * (r2[1] - r2[0])
            );
          }
        }
        dragState = null;
        render();
      };

      document.addEventListener("mousemove", _onDragMove);
      document.addEventListener("mouseup",   _onDragUp);
    });

    // ── Tooltip + pointer cursor; drag is handled by document listeners above ───

    canvas.addEventListener("mousemove", function (e) {
      if (dragState) return;  // drag active — skip tooltip
      var rect   = canvas.getBoundingClientRect();
      var cy     = e.clientY - rect.top;
      var inf    = getCanvasInfo();
      var layout = getPanelLayout(inf ? inf.cssH : 520);
      var inLegend = inf && cy >= layout.legendTop && cy <= layout.legendTop + layout.legendH;
      var onRowLabel = inf && featRowLabelAt(e.clientX - rect.left, cy, layout);
      canvas.style.cursor = inLegend ? "pointer" : (onRowLabel ? "help" : "crosshair");
      updateTooltip(e);
    });

    canvas.addEventListener("mouseleave", function () {
      if (!dragState) {
        hideTooltip();
        canvas.style.cursor = "crosshair";
      }
    });

    // ── Click: legend toggle or residue selection ────────────────────────────────

    canvas.addEventListener("click", function (e) {
      if (wasDrag) { wasDrag = false; return; }
      var rect   = canvas.getBoundingClientRect();
      var cx     = e.clientX - rect.left;
      var cy     = e.clientY - rect.top;
      var inf    = getCanvasInfo();
      var layout = getPanelLayout(inf ? inf.cssH : 520);

      // legend click → toggle track visibility
      if (cy >= layout.legendTop && cy <= layout.legendTop + layout.legendH) {
        for (var i = 0; i < legendHitBoxes.length; i++) {
          var box = legendHitBoxes[i];
          if (cx >= box.x0 && cx <= box.x1 && cy >= box.y0 && cy <= box.y1) {
            if (hiddenTracks.has(box.name)) hiddenTracks.delete(box.name);
            else hiddenTracks.add(box.name);
            render();
            return;
          }
        }
        return;
      }

      // isoform pane click → no residue selection (rows aren't tag sites)
      if (layout.isoH > 0 && cy >= layout.isoTop && cy <= layout.isoTop + layout.isoH) return;

      if (!inf || !inDataArea(cx, inf)) return;

      // suggested-marker row: snap to the triangle rather than to the pixel column, so a
      // click on an outlined alternative commits exactly that site
      if (cy >= layout.scoreTop && cy <= layout.scoreTop + SCORE_MARK_H) {
        var best = null, bestDx = 6;
        for (var s = 0; s < suggestedSites.length; s++) {
          var dx = Math.abs(posToX(suggestedSites[s], inf) - cx);
          if (dx <= bestDx) { bestDx = dx; best = suggestedSites[s]; }
        }
        if (best !== null) { shinySetPos(inputNames.residue_click, best); return; }
      }
      shinySetPos(inputNames.residue_click, xToPos(cx, inf));
    });

    // ── Dblclick: reset zoom to full range (legend dblclick is a no-op) ─────────

    canvas.addEventListener("dblclick", function (e) {
      if (wasDrag) { wasDrag = false; return; }
      var rect   = canvas.getBoundingClientRect();
      var cy     = e.clientY - rect.top;
      var inf    = getCanvasInfo();
      var layout = getPanelLayout(inf ? inf.cssH : 520);

      if (cy >= layout.legendTop && cy <= layout.legendTop + layout.legendH) return;

      // isoform row: hide it (the query row does nothing, and never resets zoom)
      if (layout.isoH > 0 && cy >= layout.isoTop && cy <= layout.isoTop + layout.isoH) {
        var rowH   = (layout.isoH - ISO_PAD) / isoIsoforms.length;
        var rowIdx = Math.floor((cy - layout.isoTop - ISO_PAD / 2) / rowH);
        var iso    = isoIsoforms[rowIdx];
        if (iso && !iso.isQuery && iso.key) shinySet(inputNames.iso_hide, iso.key);
        return;
      }

      currentRange = null;
      render();
    });
  }

  // re-fit to the window on resize, at most once per animation frame
  var resizePending = false;
  window.addEventListener("resize", function () {
    if (resizePending) return;
    resizePending = true;
    requestAnimationFrame(function () { resizePending = false; render(); });
  });

  // re-fit when the plot becomes visible (tab switch: width 0 → full); width only, so the
  // canvas's own height changes never re-trigger it
  if (window.ResizeObserver) {
    var plotWrapW = -1;
    var plotWrapObserver = new ResizeObserver(function (entries) {
      var w = Math.round(entries[0].contentRect.width);
      if (w === plotWrapW) return;
      plotWrapW = w;
      if (w > 0) render();
    });
    var observePlotWrap = function () {
      var wrap = document.getElementById("ts-plot-wrap");
      if (wrap) plotWrapObserver.observe(wrap);
      else setTimeout(observePlotWrap, 250);  // UI not built yet
    };
    observePlotWrap();
  }

  /* ── 3Dmol viewer ──────────────────────────────────────────────────────────── */

  function initViewer(pdbStr) {
    var container = document.getElementById("ts-viewer-container");
    if (!container) return;

    // Clear any existing viewer so stale canvases don't stack on re-init
    if (viewerObserver) {
      viewerObserver.disconnect();
      viewerObserver = null;
    }
    if (viewer) {
      viewer.clear();
      viewer = null;
    }
    container.innerHTML = "";

    viewer = $3Dmol.createViewer(container, {
      backgroundColor: "white", backgroundAlpha: 0,
      hoverDuration: 100,
      antialias: true,
    });
    viewer.addModel(pdbStr, "pdb");
    viewer.setStyle({}, { cartoon: { color: "spectrum" } });

    viewer.setClickable({}, true, function (atom) {
      if (!atom || atom.resi == null) return;
      shinySetPos(inputNames.struct_click, parseInt(atom.resi));
    });

    viewer.setHoverable({}, true,
      function (atom) {
        if (atom._label) return;
        atom._label = viewer.addLabel(
          atom.resn + " " + atom.resi + (atom.chain ? " " + atom.chain : ""),
          { position: atom, backgroundColor: "black", backgroundOpacity: 0.75,
            fontColor: "white", fontSize: 12, borderThickness: 0 }
        );
        viewer.render();
      },
      function (atom) {
        if (atom._label) {
          viewer.removeLabel(atom._label);
          delete atom._label;
          viewer.render();
        }
      }
    );

    viewer.resize();
    viewer.zoomTo();
    viewer.render();

    // A container that collapses to zero size (layout shift after a click-added site, tab
    // switch) leaves a zero-size framebuffer and a blank canvas; resize again once it has
    // area so the next draw works.
    if (window.ResizeObserver) {
      viewerObserver = new ResizeObserver(function (entries) {
        var r = entries[0].contentRect;
        if (viewer && r.width > 0 && r.height > 0) {
          viewer.resize();
          viewer.render();
        }
      });
      viewerObserver.observe(container);
    }
  }

  function setViewerBackground(bg) {
    currentBg = bg;
    document.querySelectorAll(".ts-bg-btn").forEach(function (btn) {
      var isBg = btn.getAttribute("onclick") || "";
      btn.classList.toggle("ts-bg-btn-active", isBg.indexOf("'" + bg + "'") !== -1);
    });
    if (!viewer) return;
    if (bg === "transparent") {
      viewer.setBackgroundColor(0xffffff, 0);
    } else {
      viewer.setBackgroundColor(bg);
    }
    viewer.render();
  }

  function applyViewerColors() {
    if (!viewer) return;

    if (perResidueColors.length === 0) {
      viewer.setStyle({}, { cartoon: { color: "spectrum" } });
    } else {
      viewer.setStyle({}, { cartoon: {} });
      for (var i = 0; i < perResidueColors.length; i++) {
        viewer.setStyle({ resi: i + 1 }, { cartoon: { color: perResidueColors[i] || "#888888" } });
      }
    }

    // sidechain sticks for site residues, colored like their cartoon segment
    sidechainResidues.forEach(function (pos) {
      viewer.addStyle({ resi: pos }, { stick: { color: perResidueColors[pos - 1] || "#888888",
                                                 radius: 0.2 } });
    });

    committedSet.forEach(function (pos) {
      viewer.setStyle({ resi: pos }, { cartoon: { color: "#28a745" } });
      viewer.addStyle({ resi: pos }, { stick: { colorscheme: "amino", radius: 0.2 } });
      viewer.addStyle({ resi: pos }, { sphere: { colorscheme: "amino", scale: 0.4 } });
    });

    viewer.render();
  }

  /* ── Exposed globals ─────────────────────────────────────────────────────────── */

  window.tsZoomIn = function () {
    var r    = getXRange();
    var mid  = (r[0] + r[1]) / 2;
    var half = (r[1] - r[0]) / 2 / 1.5;
    currentRange = clampRange(mid - half, mid + half);
    render();
  };

  window.tsZoomOut = function () {
    var r    = getXRange();
    var mid  = (r[0] + r[1]) / 2;
    var half = (r[1] - r[0]) / 2 * 1.5;
    currentRange = clampRange(mid - half, mid + half);
    render();
  };

  // Switch drag mode; clicking the active button reverts to default (zoom/set-region).
  window.tsSetMode = function (mode) {
    dragMode = (dragMode === mode && mode !== "zoom") ? "zoom" : mode;
    document.querySelectorAll(".ts-mode-btn").forEach(function (btn) {
      var onclick = btn.getAttribute("onclick") || "";
      var isMode  = onclick.indexOf("tsSetMode") !== -1;
      btn.classList.toggle("ts-mode-active", isMode && onclick.indexOf("'" + dragMode + "'") !== -1);
    });
  };

  window.tsResetZoom = function () {
    currentRange = null;
    render();
  };

  window.tsSetColorBy = function (btn, value, inputId) {
    document.querySelectorAll(".ts-colorby-btn").forEach(function (b) {
      b.classList.remove("ts-colorby-active");
    });
    btn.classList.add("ts-colorby-active");
    shinySet(inputId, value);
  };

  window.tsSetBackground = function (bg) { setViewerBackground(bg); };

  // Save a Blob/text as a file download.
  function saveText(text, filename, mime) {
    var a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([text], { type: mime }));
    a.download = filename;
    a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 1000);
  }

  // Render the 3D viewer at `dpi` (pixels per CSS inch of 96) and hand back {uri}.
  // The container is temporarily enlarged with flex disabled so both axes scale.
  function captureStructure(dpi, cb) {
    var container = document.getElementById("ts-viewer-container");
    var origW = container.offsetWidth;
    var origH = container.offsetHeight;
    var origFlex = container.style.flex;
    // 3Dmol multiplies by devicePixelRatio itself; cancel it so output px = css px * dpi/96
    var scale = (dpi / 96) / (window.devicePixelRatio || 1);

    container.style.flex   = "none";
    container.style.width  = Math.round(origW * scale) + "px";
    container.style.height = Math.round(origH * scale) + "px";
    viewer.resize();
    viewer.render();

    setTimeout(function () {
      var uri = viewer.getCanvas().toDataURL("image/png");
      container.style.flex   = origFlex;
      container.style.width  = origW + "px";
      container.style.height = origH + "px";
      viewer.resize();
      viewer.render();
      cb({ uri: uri });
    }, 120);
  }

  // CRC-32 of a byte array (PNG chunk checksum).
  function crc32(bytes) {
    var c, crc = 0xffffffff;
    for (var i = 0; i < bytes.length; i++) {
      c = (crc ^ bytes[i]) & 0xff;
      for (var k = 0; k < 8; k++) c = (c & 1) ? (0xedb88320 ^ (c >>> 1)) : (c >>> 1);
      crc = (crc >>> 8) ^ c;
    }
    return (crc ^ 0xffffffff) >>> 0;
  }

  // Return a PNG data URI with a pHYs chunk so viewers report `dpi` as its resolution.
  function setPngDpi(uri, dpi) {
    var bin = atob(uri.split(",")[1]);
    var bytes = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    var ppm = Math.round(dpi / 0.0254);
    var chunk = new Uint8Array(21);          // length(4) + "pHYs"(4) + data(9) + crc(4)
    var dv = new DataView(chunk.buffer);
    dv.setUint32(0, 9);
    chunk.set([0x70, 0x48, 0x59, 0x73], 4);
    dv.setUint32(8, ppm);
    dv.setUint32(12, ppm);
    chunk[16] = 1;                           // unit: metre
    dv.setUint32(17, crc32(chunk.subarray(4, 17)));
    // insert right after IHDR (8-byte signature + 25-byte IHDR chunk)
    var out = new Uint8Array(bytes.length + 21);
    out.set(bytes.subarray(0, 33), 0);
    out.set(chunk, 33);
    out.set(bytes.subarray(33), 54);
    var str = "";
    for (var j = 0; j < out.length; j++) str += String.fromCharCode(out[j]);
    return "data:image/png;base64," + btoa(str);
  }

  // Crop a PNG data URI to the bounding box of its non-background pixels (background =
  // the top-left pixel) plus a small margin; cb receives {uri, w, h} in pixels.
  function cropToContent(uri, cb) {
    var img = new Image();
    img.onload = function () {
      var c = document.createElement("canvas");
      c.width = img.width;
      c.height = img.height;
      var cx = c.getContext("2d");
      cx.drawImage(img, 0, 0);
      var d = cx.getImageData(0, 0, c.width, c.height).data;
      var bg = [d[0], d[1], d[2], d[3]];
      var x0 = c.width, y0 = c.height, x1 = -1, y1 = -1;
      for (var y = 0; y < c.height; y++) {
        for (var x = 0; x < c.width; x++) {
          var i = (y * c.width + x) * 4;
          // pixel differs from the background in any channel (incl. alpha)
          if (Math.abs(d[i] - bg[0]) > 8 || Math.abs(d[i + 1] - bg[1]) > 8 ||
              Math.abs(d[i + 2] - bg[2]) > 8 || Math.abs(d[i + 3] - bg[3]) > 8) {
            if (x < x0) x0 = x;
            if (x > x1) x1 = x;
            if (y < y0) y0 = y;
            if (y > y1) y1 = y;
          }
        }
      }
      if (x1 < 0) { cb({ uri: uri, w: c.width, h: c.height }); return; }  // blank image
      var m = Math.round(0.02 * Math.max(x1 - x0, y1 - y0));
      x0 = Math.max(0, x0 - m); y0 = Math.max(0, y0 - m);
      x1 = Math.min(c.width - 1, x1 + m); y1 = Math.min(c.height - 1, y1 + m);
      var w = x1 - x0 + 1, h = y1 - y0 + 1;
      var out = document.createElement("canvas");
      out.width = w;
      out.height = h;
      out.getContext("2d").drawImage(c, x0, y0, w, h, 0, 0, w, h);
      cb({ uri: out.toDataURL("image/png"), w: w, h: h });
    };
    img.src = uri;
  }

  // Reset the structure camera to the default whole-protein view
  window.tsResetStructureView = function () {
    if (!viewer) return;
    viewer.zoomTo();
    viewer.render();
  };

  // Structure PNG: the current view at PNG_DPI, cropped to the molecule, with the DPI
  // written into the file's metadata.
  var PNG_DPI = 600;
  window.tsDownloadStructurePng = function () {
    if (!viewer) return;
    var dpi = PNG_DPI;
    captureStructure(dpi, function (cap) {
      cropToContent(cap.uri, function (img) {
        var a = document.createElement("a");
        a.href = setPngDpi(img.uri, dpi);
        a.download = "structure_" + dpi + "dpi.png";
        a.click();
      });
    });
  };

  // Plot SVG: redraws the current view (zoom range, hidden tracks) onto a canvas2svg
  // context, so output is true vector (selection rubber band excluded).
  window.tsDownloadPlotSvg = function () {
    var inf = getCanvasInfo();
    if (!inf || typeof C2S === "undefined") return;
    var ctx = new C2S(inf.cssW, inf.cssH);
    drawPlotLayers(ctx, inf, getPanelLayout(inf.cssH));
    saveText(ctx.getSerializedSvg(true), "plot.svg", "image/svg+xml");
  };

  window.tsRemoveSite = function (pos, inputId) {
    Shiny.setInputValue(inputId, pos, { priority: "event" });
  };

  /* ── Custom message handlers (Python → JS) ─────────────────────────────────── */

  // Main initialization: receives title, lineTracks, rangeFeatures, seq, inputs
  Shiny.addCustomMessageHandler("tagsites_set_plot", function (msg) {
    inputNames    = msg.inputs || {};
    plotTitle     = msg.title  || "";
    var runTitleEl = document.getElementById("ts-run-title");
    if (runTitleEl) runTitleEl.textContent = plotTitle;
    plotYMax      = 1.0;
    lineTracks    = msg.lineTracks    || [];
    // only conservation (blast) and pLDDT lines start visible; SASA, phastCons, property
    // scores and hydrophobicity start hidden — a click on the legend brings any back.
    // Matching uses the raw column id; tr.name is the display label.
    var defaultHidden = lineTracks
      .filter(function (tr) { return !/_(blast|plddt)$/.test(tr.id || tr.name); })
      .map(function (tr) { return tr.name; });
    rangeFeatures = msg.rangeFeatures || [];
    featureRows   = msg.featureRows || [];
    seqArray      = (msg.seq || "").split("");
    scoreTrack    = msg.scoreTrack    || [];
    scoreFlags    = msg.scoreFlags    || [];
    scoreMasked   = msg.scoreMasked   || [];
    scoreMaskReasons = msg.scoreMaskReasons || [];
    scoreMax      = (typeof msg.scoreMax === "number" && msg.scoreMax > 0) ? msg.scoreMax : 1;
    suggestedSites = msg.suggestedSites || [];
    suggestedRegions = msg.suggestedRegions || [];
    terminusSites = msg.terminusSites || {};
    var isoformPane   = msg.isoformPane || {};
    isoIsoforms       = isoformPane.isoforms || [];
    isoExonBoundaries = isoformPane.exonBoundaries || [];
    isoHidden         = isoformPane.nHidden || 0;
    hiddenTracks  = new Set(defaultHidden);
    committedSet.clear();
    perResidueColors = [];
    currentRange     = null;
    dragMode         = "zoom";
    // reset toolbar — set-region (zoom) is the default active mode
    document.querySelectorAll(".ts-mode-btn").forEach(function (btn) {
      var onclick = btn.getAttribute("onclick") || "";
      btn.classList.toggle("ts-mode-active",
        onclick.indexOf("tsSetMode") !== -1 && onclick.indexOf("'zoom'") !== -1);
    });

    // attach interactions exactly once per canvas element
    var canvas = document.getElementById("ts_plot_div");
    if (canvas && !canvas._tsInteractive) {
      canvas._tsInteractive = true;
      initCanvasInteractions(canvas);
    }
    ensureTooltip();
    buildLegend();
    render();
  });

  Shiny.addCustomMessageHandler("tagsites_init_struct", function (msg) {
    inputNames = msg.inputs;
    var pane = document.getElementById("ts-struct-pane");
    if (pane) {
      pane.style.display = "flex";
      pane.classList.remove("ts-no-struct");
    }
    initViewer(msg.pdb);
  });

  Shiny.addCustomMessageHandler("tagsites_clear_struct", function (msg) {
    if (viewerObserver) {
      viewerObserver.disconnect();
      viewerObserver = null;
    }
    if (viewer) {
      viewer.clear();
      viewer = null;
    }
    var container = document.getElementById("ts-viewer-container");
    if (container) {
      container.innerHTML = '<div class="ts-no-struct-msg">No structure</div>';
    }
    var legend = document.getElementById("ts-struct-legend");
    if (legend) legend.innerHTML = "";
    // keep the pane visible with its buttons inactive so the layout does not jump
    var pane = document.getElementById("ts-struct-pane");
    if (pane) {
      pane.style.display = "flex";
      pane.classList.add("ts-no-struct");
    }
  });

  Shiny.addCustomMessageHandler("tagsites_set_states", function (msg) {
    committedSet = new Set(msg.committed);
    render();
    applyViewerColors();
  });

  // Incremental rescore: score row + isoform pane only. Unlike tagsites_set_plot (the
  // load handler), this preserves zoom, committed sites, hidden tracks, and drag mode —
  // needed so toggling an Advanced/Rescoring control doesn't wipe the user's view.
  Shiny.addCustomMessageHandler("tagsites_set_scores", function (msg) {
    scoreTrack       = msg.scoreTrack       || [];
    scoreFlags       = msg.scoreFlags       || [];
    scoreMasked      = msg.scoreMasked      || [];
    scoreMaskReasons = msg.scoreMaskReasons || [];
    scoreMax         = (typeof msg.scoreMax === "number" && msg.scoreMax > 0) ? msg.scoreMax : 1;
    suggestedSites   = msg.suggestedSites   || [];
    suggestedRegions = msg.suggestedRegions || [];
    terminusSites    = msg.terminusSites    || {};
    if (msg.isoformPane) {
      isoIsoforms       = msg.isoformPane.isoforms       || [];
      isoExonBoundaries = msg.isoformPane.exonBoundaries || [];
      isoHidden         = msg.isoformPane.nHidden || 0;
    }
    render();
  });

  Shiny.addCustomMessageHandler("tagsites_set_colors", function (msg) {
    perResidueColors = msg.colors || [];
    sidechainResidues = msg.sticks || [];
    applyViewerColors();
    // when no data colors are set (None), show the default N→C rainbow legend
    var legend = msg.legend || (perResidueColors.length === 0 ? {type: "rainbow"} : null);
    renderStructLegend(legend);
  });

  // ── Structure color legend ─────────────────────────────────────────────────────

  // gradient CSS strings — must match the Python colormaps in utils/results.py
  var _CMAP_CSS = {
    viridis: "linear-gradient(to right," +
      "#440154,#48306e,#3e4989,#31688e,#26838f,#1f9e89,#35b779,#6ece58,#b5de2b,#fde725)",
    plasma:  "linear-gradient(to right,#0d0887,#7e03a8,#cb4679,#f89540,#f0f921)",
    cool:    "linear-gradient(to right,#00ffff,#ff00ff)",
    // pLDDT gradient: stops at band boundaries (0%, 50%, 70%, 100%)
    plddt:   "linear-gradient(to right,#ff7d45 0%,#ffdb13 50%,#65cbf3 70%,#0053d6 100%)",
    // blue-white-red diverging: polar (buried/hydrophilic) → hydrophobic surface exposure
    bwr:     "linear-gradient(to right,#2166ac,#f7f7f7,#b2182b)",
    // white → black, as the UCSC browser draws phastCons
    grays:   "linear-gradient(to right,#ffffff,#000000)",
  };

  // rainbow N→C matches 3Dmol's default chain-spectrum coloring
  var _RAINBOW_CSS = "linear-gradient(to right,#0000ff,#00ffff,#00ff00,#ffff00,#ff0000)";

  function renderStructLegend(legend) {
    var el = document.getElementById("ts-struct-legend");
    if (!el) return;
    if (!legend) { el.innerHTML = ""; return; }

    if (legend.type === "gradient") {
      var gradCSS = _CMAP_CSS[legend.cmap] || _CMAP_CSS.viridis;
      el.innerHTML =
        '<div class="ts-sleg-label">' + legend.label + '</div>' +
        '<div class="ts-sleg-bar-row">' +
          '<span class="ts-sleg-tick">' + legend.vmin + '</span>' +
          '<div class="ts-sleg-bar" style="background:' + gradCSS + '"></div>' +
          '<span class="ts-sleg-tick">' + legend.vmax + '</span>' +
        '</div>';
    } else if (legend.type === "rainbow") {
      el.innerHTML =
        '<div class="ts-sleg-label">N → C</div>' +
        '<div class="ts-sleg-bar-row">' +
          '<span class="ts-sleg-tick">N</span>' +
          '<div class="ts-sleg-bar" style="background:' + _RAINBOW_CSS + '"></div>' +
          '<span class="ts-sleg-tick">C</span>' +
        '</div>';
    } else if (legend.type === "categorical") {
      var items = (legend.items || []).map(function (it) {
        return '<div class="ts-sleg-item">' +
          '<span class="ts-sleg-swatch" style="background:' + it.color + '"></span>' +
          '<span class="ts-sleg-name">' + it.label + '</span>' +
        '</div>';
      }).join("");
      el.innerHTML = '<div class="ts-sleg-cat">' + items + '</div>';
    }
  }

  Shiny.addCustomMessageHandler("tagsites_set_bg", function (msg) {
    setViewerBackground(msg.bg);
  });

  // Update task log textareas in-place so scroll position and user-resize are preserved.
  // Show a spinner next to the file input when a .zip bundle is selected.
  document.addEventListener("change", function (e) {
    var inp = e.target;
    if (inp.type !== "file" || !inp.files || !inp.files.length) return;
    var cardBody = inp.closest(".card-body");
    if (!cardBody) return;
    var spinner = cardBody.querySelector(".ts-bundle-spinner");
    if (!spinner) return;
    spinner.style.display = inp.files[0].name.toLowerCase().endsWith(".zip") ? "flex" : "none";
  });

  Shiny.addCustomMessageHandler("tagsites_bundle_done", function (msg) {
    document.querySelectorAll(".ts-bundle-spinner").forEach(function (el) {
      el.style.display = "none";
    });
  });

  // Disable a "Fetch"/"Search" button and show its spinner while the server-side
  // call is in flight, so repeat clicks can't queue up. doneMessage is sent by the
  // server once the call finishes (success, failure, or timeout).
  //
  // warnMs/failMs add progressive feedback beside the spinner, and the failMs timer
  // doubles as a watchdog: it re-enables the button even if the done message never
  // arrives at all (a dropped websocket on shinyapps.io, say), so the spinner can no
  // longer be left running forever the way it was in issue #64.
  function wireBlockingButton(btnClass, wrapClass, spinnerClass, doneMessage,
                              warnMs, failMs, warnText, failText, startMessage) {
    var timers = [];

    function clearTimers() {
      timers.forEach(clearTimeout);
      timers = [];
    }

    function noteEl(container) {
      if (!container) return null;
      var el = container.querySelector(".ts-blocking-note");
      if (!el) {
        el = document.createElement("span");
        el.className = "ts-blocking-note";
        el.style.marginLeft = "0.5rem";
        el.style.fontSize = "0.85rem";
        container.appendChild(el);
      }
      return el;
    }

    function release() {
      document.querySelectorAll(btnClass).forEach(function (btn) {
        btn.disabled = false;
      });
      document.querySelectorAll(spinnerClass).forEach(function (el) {
        el.style.display = "none";
      });
    }

    // disable the container's button, show its spinner and arm the timers
    function start(container) {
      if (!container) return;
      container.querySelectorAll(btnClass).forEach(function (btn) {
        btn.disabled = true;
      });
      var spinner = container.querySelector(spinnerClass);
      if (spinner) spinner.style.display = "flex";

      clearTimers();
      var note = noteEl(container);
      if (note) note.textContent = "";
      if (note && warnMs) {
        timers.push(setTimeout(function () {
          note.textContent = warnText;
          note.style.color = "#b45309";      // amber
        }, warnMs));
      }
      if (note && failMs) {
        timers.push(setTimeout(function () {
          note.textContent = failText;
          note.style.color = "#b91c1c";      // red
          release();
        }, failMs));
      }
    }

    document.addEventListener("click", function (e) {
      var btn = e.target.closest(btnClass);
      if (!btn) return;
      start(btn.closest(wrapClass));
    });

    // a server-initiated call (e.g. the automatic genomic fetch) shows the same state
    if (startMessage) {
      Shiny.addCustomMessageHandler(startMessage, function (msg) {
        start(document.querySelector(wrapClass));
      });
    }

    Shiny.addCustomMessageHandler(doneMessage, function (msg) {
      clearTimers();
      // a msg without ok:false is a success — clear the note. On a timeout the
      // server stays quiet and leaves the red line the timer already wrote.
      if (!msg || msg.ok !== false) {
        document.querySelectorAll(".ts-blocking-note").forEach(function (el) {
          el.textContent = "";
        });
      }
      release();
    });
  }

  // 20 s matches warn_at_s in ensembl.config.json; 80 s covers the isoform check
  // (setup_server.ISOFORM_BUDGET_S, 30 s) plus the region fetch (total_timeout_s, 40 s)
  wireBlockingButton(".ts-genomic-fetch-btn", ".ts-genomic-fetch-wrap",
                      ".ts-genomic-spinner", "tagsites_genomic_fetch_done",
                      20000, 80000, "Taking a while…",
                      "Fetch timed out. Try again?", "tagsites_genomic_fetch_start");
  wireBlockingButton(".ts-uniprot-search-btn", ".ts-uniprot-search-wrap",
                      ".ts-uniprot-spinner", "tagsites_uniprot_search_done",
                      20000, 40000, "Taking a while…",
                      "Search timed out. Try again?");

  Shiny.addCustomMessageHandler("tagsites_trigger_download", function (msg) {
    var link = document.getElementById("progress-download_results");
    if (link) link.click();
  });

  Shiny.addCustomMessageHandler("tagsites_update_logs", function (msg) {
    (msg.updates || []).forEach(function (u) {
      var el = document.getElementById(u.id);
      if (!el) return;
      // only auto-scroll if the user hasn't scrolled up
      var atBottom = el.scrollHeight - el.scrollTop <= el.clientHeight + 4;
      el.value = u.log;
      if (atBottom) el.scrollTop = el.scrollHeight;
    });
  });
})();
