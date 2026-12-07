/* ARIADNE monitor and report: one page for a pathway run.
 *
 * Data comes from the monitor server (/api/...) or, in an exported report,
 * from window.ARIADNE_EMBED. Everything is drawn with plain SVG/canvas; the
 * 3D panel uses NGL.
 *
 * The page computes no couplings. T_DA values, paths and statistics come from
 * the run (state.stats is computed in runstats.py); per-step decay factors come
 * from stepcost.py, which checks that they add up to the plugin's T_DA.
 */
"use strict";

const EMBED = window.ARIADNE_EMBED || null;
const SVGNS = "http://www.w3.org/2000/svg";
// The most frequent routes get a colour each; the rest share OTHER.
const ROUTE_COLOURS = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e",
  "#17becf", "#8c564b", "#e377c2"];
const OTHER = "#bdb7ab";
const N_TOP_ROUTES = 10;
// Step types: the graph and 3D use the run's VMD colours; charts use these,
// which stay readable on white (VMD's yellow does not).
const TYPE_COLOUR = { c: "#6b7785", h: "#1f77b4", t: "#c2410c" };
const TYPE_NAME = { c: "covalent", h: "H-bond", t: "through-space" };
const BOND_NAME = { c: "covalent", h: "hbond", t: "through_space", "-": "" };
const DASH = { c: "", h: "6 3", t: "1.5 3.5" };
const CHOKE_SHOW = 0.30;     // residues on at least this share of paths are listed
const CHOKE_BAND = 0.90;     // ... and from this share they count as chokepoints
const GRAPH_MIN_SHARE = 0.02; // the graph leaves out residues on fewer paths than this

const S = {
  state: null, etag: null,
  tab: "overview",
  selected: null,          // selected frame
  mode: "frame", level: null, levelChosen: false, weight: "frames",
  window: null,            // [t0_ps, t1_ps] or null
  routeFilter: null,       // route id or null
  routeSearch: "", routesShown: 50,
  highlightEdge: null,     // "a>b" atom ids: the step picked in the graph or staircase
  pathOnly: true,          // graph, selected frame: hide what its path does not visit
  playing: false, playTimer: null,
  stripColour: "route",
  rank: new Map(),         // route id -> 0-based rank by frequency
  resByKey: new Map(),
  scene: null, coordsCache: new Map(),
  geometry: null, geometryVersion: null, comparison: 0, driver: null,
  stepsOpen: false,
  vmd: null,
};

// ------------------------------------------------------------------ helpers

const $ = (id) => document.getElementById(id);
function el(tag, attrs = {}, parent = null) {
  const node = document.createElementNS(SVGNS, tag);
  for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
  if (parent) parent.appendChild(node);
  return node;
}
function txt(parent, x, y, text, attrs = {}) {
  const t = el("text", { x, y, ...attrs }, parent);
  t.textContent = text;
  return t;
}
function esc(s) {
  return String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
}
function routeColour(id) {
  if (id == null || id < 0) return "#999";
  const r = S.rank.get(id);
  return r != null && r < ROUTE_COLOURS.length ? ROUTE_COLOURS[r] : OTHER;
}
function routeName(id) { const r = S.rank.get(id); return r == null ? "–" : `#${r + 1}`; }
function viridis(t) {
  t = Math.max(0, Math.min(1, t));
  const stops = [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]];
  const x = t * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(x)), f = x - i;
  const c = stops[i].map((v, k) => Math.round(v + f * (stops[i + 1][k] - v)));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}
function fmtTime(s) {
  if (s == null) return "–";
  if (s < 90) return `${Math.round(s)} s`;
  if (s < 5400) return `${Math.round(s / 60)} min`;
  return `${(s / 3600).toFixed(1)} h`;
}
const MINUS = "−";
function num(v, d = 2) { return v == null || !isFinite(v) ? "–" : v.toFixed(d).replace("-", MINUS); }
/** 9.09×10⁻¹⁷ as HTML. */
function sci(v, d = 2) {
  if (v == null || !isFinite(v)) return "–";
  if (v === 0) return "0";
  const e = Math.floor(Math.log10(Math.abs(v)));
  const m = v / 10 ** e;
  return `${m.toFixed(d)}×10<sup>${String(e).replace("-", MINUS)}</sup>`;
}
function sciPlain(v) { return v == null ? "–" : v.toExponential(2).replace("e-", "e−"); }
function ci(pair, d = 2) { return pair ? `${num(pair[0], d)} to ${num(pair[1], d)}` : null; }
function pct(x, d = 0) { return x == null ? "–" : `${(100 * x).toFixed(d)}%`; }
function mean(a) { return a.length ? a.reduce((s, v) => s + v, 0) / a.length : null; }
function quantile(sorted, q) {
  if (!sorted.length) return null;
  const p = q * (sorted.length - 1), lo = Math.floor(p), hi = Math.min(lo + 1, sorted.length - 1);
  return sorted[lo] + (sorted[hi] - sorted[lo]) * (p - lo);
}
function niceStep(range, target) {
  const raw = range / Math.max(1, target), p = 10 ** Math.floor(Math.log10(raw));
  for (const m of [1, 2, 2.5, 5, 10]) if (m * p >= raw) return m * p;
  return 10 * p;
}
/** Decimals that show every tick of this step distinctly (0.25 -> 2). */
function stepDecimals(step) {
  for (let d = 0; d < 6; d++) if (Math.abs(Math.round(step * 10 ** d) - step * 10 ** d) < 1e-6) return d;
  return 6;
}
function frameTime(f) {
  const r = S.state.run;
  return r.t0_ps == null || r.dt_ps == null ? null : r.t0_ps + f * r.dt_ps;
}
const tip = $("tooltip");
function showTip(evt, html) {
  tip.innerHTML = html; tip.style.display = "block";
  const x = Math.max(4, Math.min(window.innerWidth - tip.offsetWidth - 8, evt.clientX + 14));
  let y = evt.clientY + 14;
  if (y + tip.offsetHeight > window.innerHeight - 4) y = evt.clientY - tip.offsetHeight - 10;
  tip.style.left = x + "px"; tip.style.top = Math.max(4, y) + "px";
}
function hideTip() { tip.style.display = "none"; }
function resKeyOf(aid) { const a = S.state.atoms[aid]; return `${a[4]}:${a[2]}`; }
function resLabel(rkey) {
  const r = S.resByKey.get(rkey);
  return r ? r.label : rkey;
}
function atomLabel(aid) {
  const a = S.state.atoms[aid];
  return `${resLabel(resKeyOf(aid))} ${a[3]}`;
}
function svgSize(svg, defH) {
  const W = svg.clientWidth || svg.parentNode.clientWidth || 600;
  const H = svg.clientHeight || defH;
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  return [W, H];
}
function emptyPlot(svg, text) {
  svg.innerHTML = "";
  const [, H] = svgSize(svg, 200);
  txt(svg, 12, Math.min(40, H / 2), text, { fill: "#6b6b70", "font-size": 13 });
}
/** Axis title on the left, rotated. */
function yTitle(ax, H, m, text) {
  const cy = (H - m.b + m.t) / 2;
  txt(ax, 12, cy, text, { transform: `rotate(-90 12 ${cy})`, "text-anchor": "middle" });
}
const isReport = () => !!EMBED;
const isLive = () => !EMBED && S.state && (S.state.run.status === "running");

// ------------------------------------------------------------------ data

async function fetchState() {
  if (EMBED) return EMBED.state;
  const headers = S.etag ? { "If-None-Match": S.etag } : {};
  const res = await fetch("/api/state", { headers, cache: "no-store" });
  if (res.status === 304) return null;
  S.etag = res.headers.get("ETag");
  return res.json();
}
async function fetchScene() {
  if (EMBED) return EMBED.scene;
  const info = await (await fetch("/api/scene", { cache: "no-store" })).json();
  if (!info.n_atoms) return null;
  info.pdb = await (await fetch("/api/scene.pdb", { cache: "no-store" })).text();
  return info;
}
let _embedFrames = null;
function nearestEmbedded(frame) {
  if (!_embedFrames) _embedFrames = Object.keys(EMBED.coords).map(Number).sort((a, b) => a - b);
  let best = null;
  for (const f of _embedFrames) if (best == null || Math.abs(f - frame) < Math.abs(best - frame)) best = f;
  return best;
}
async function fetchCoords(frame) {
  if (S.coordsCache.has(frame)) return S.coordsCache.get(frame);
  let arr = null;
  if (EMBED) {
    const b64 = EMBED.coords[String(frame)];
    if (b64) {
      const bin = atob(b64), bytes = new Uint8Array(bin.length);
      for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
      arr = new Float32Array(bytes.buffer);
    }
  } else {
    const res = await fetch(`/api/coords/${frame}`, { cache: "no-store" });
    if (res.ok) arr = new Float32Array(await res.arrayBuffer());
  }
  if (arr) {
    if (S.coordsCache.size > 300) S.coordsCache.clear();
    S.coordsCache.set(frame, arr);
  }
  return arr;
}
async function fetchGeometry() {
  if (EMBED) return EMBED.geometry;
  return (await fetch("/api/geometry", { cache: "no-store" })).json();
}

// ------------------------------------------------------------------ derived

function framesById() {
  if (S._fbi && S._fbiState === S.state) return S._fbi;
  const m = new Map();
  for (const row of S.state.frames) m.set(row[0], row);
  S._fbi = m; S._fbiState = S.state;
  return m;
}
function okFrames() {
  return S.state.frames.filter((r) => r[3] === 0 && r[2] && S.state.paths[String(r[0])]);
}
function computedSorted() { return S.state.frames.map((r) => r[0]); }
function inWindow(r) { return !S.window || (r[1] != null && r[1] >= S.window[0] && r[1] <= S.window[1]); }
/** Frames the views show: with a path, inside the time window and route filter. */
function filteredFrames() {
  return okFrames().filter((r) => inWindow(r) && (S.routeFilter == null || r[4] === S.routeFilter));
}
function stepsOf(frame) {
  const g = S.geometry;
  return g && g.steps && g.steps.frames ? g.steps.frames[String(frame)] || null : null;
}
// ------------------------------------------------------------------ step costs in the graph
//
// A step's cost is log10 eps (<= 0, stepcost.py); a path's costs add up to
// log10 T_DA. The graph colours steps on a FIXED scale, so that colours mean
// the same in every run and mutants can be compared side by side.

const COST_FLOOR = -2;    // log10 eps at and below which the colour saturates (eps <= 0.01)
const COST_STOPS = [[255, 245, 200], [254, 196, 79], [236, 112, 20], [204, 46, 16], [103, 0, 13]];
// One highlight colour for a picked step in the graph, the staircase and 3D;
// cyan, so it is not mistaken for a cost (yellow to red) or a VMD path colour.
const HL = "#00a3cc";
function costColour(c) {
  if (c == null || !isFinite(c)) return "#9b978f";
  const t = Math.max(0, Math.min(1, c / COST_FLOOR));
  const x = t * (COST_STOPS.length - 1), i = Math.min(COST_STOPS.length - 2, Math.floor(x)), f = x - i;
  const v = COST_STOPS[i].map((u, k) => Math.round(u + f * (COST_STOPS[i + 1][k] - u)));
  return `rgb(${v[0]},${v[1]},${v[2]})`;
}
/** Stroke width of a path step: grows as log10 eps falls, so weak links are fat. */
function costWidth(c) { return c == null ? 3.2 : 2 + 2.4 * Math.min(3, Math.max(0, -c)); }
/** eps to 3 significant figures (HTML). */
function fmtEps(eps) {
  if (eps == null || !isFinite(eps)) return "–";
  return eps >= 1e-3 ? eps.toPrecision(3) : sci(eps, 2);
}
function hasStepCosts() {
  const g = S.geometry;
  return !!(g && g.steps && g.steps.frames && Object.keys(g.steps.frames).length);
}
/** log10 eps of a covalent step under the run's parameters, or null. */
function covalentCost() {
  const g = S.geometry;
  const e = g && g.steps && g.steps.params ? g.steps.params.epsc : null;
  return e ? Math.log10(e) : null;
}

/* Steps of frame f's best path: {steps: [{k, a, b, code, c, r, eps, share,
 * run}], n, total, weakest, hasCosts}. Step k (1-based) joins path atoms k-1
 * and k; c is its log10 eps, run the running log10 T_DA after it, share =
 * c / total (its part of log10 T_DA); total = sum of c = log10 T_DA; weakest
 * the index into steps of the most negative c. Without step costs, c, r, eps,
 * share and run are null and weakest is -1. */
function frameSteps(frame) {
  const p = S.state.paths[String(frame)];
  if (!p) return null;
  const [ids, codes] = p;
  let sc = stepsOf(frame);
  if (sc && sc.c.length !== ids.length - 1) sc = null;   // never draw costs that do not fit the path
  const steps = [];
  let total = 0, weakest = -1;
  for (let k = 1; k < ids.length; k++) {
    const c = sc ? sc.c[k - 1] : null;
    if (sc) total += c;
    steps.push({ k, a: ids[k - 1], b: ids[k], code: codes[k], c, r: sc ? sc.r[k - 1] : null,
      eps: sc ? 10 ** c : null, share: null, run: sc ? total : null });
    if (sc && (weakest < 0 || c < steps[weakest].c)) weakest = steps.length - 1;
  }
  if (sc) for (const s of steps) s.share = total < 0 ? s.c / total : null;
  return { steps, n: steps.length, total: sc ? total : null, weakest, hasCosts: !!sc };
}

/** Why frame f has no step costs (for the graph legend). */
function noCostReason(frame) {
  if (!S.state.has_coords) return "Per-step costs need stored coordinates; this run has none (for an older run: ariadne coords RUNDIR).";
  const g = S.geometry;
  if (!g || !g.steps) return "Reading per-step costs from the stored coordinates…";
  if (g.steps.error) return `No per-step costs: ${g.steps.error}.`;
  const bad = (g.steps.failed || []).find((x) => x[0] === frame);
  if (bad) return `Frame ${frame} has no per-step costs: rebuilt from its coordinates they do not add up to the plugin's log₁₀ T_DA (${bad[1]}).`;
  return `Frame ${frame} has no per-step costs (no stored coordinates for it).`;
}

/** Toggle the shared step highlight ("a>b" atom ids) and redraw what shows it. */
function setHighlight(key) {
  S.highlightEdge = S.highlightEdge === key ? null : key;
  renderPane(); update3D();
}

function updateDerived() {
  const st = S.state;
  S.resByKey = new Map(st.residues.map((r) => [r.key, r]));
  const sorted = [...st.routes].sort((a, b) => b.count - a.count || a.id - b.id);
  S.rank = new Map(sorted.map((r, i) => [r.id, i]));
  S.routesRanked = sorted;
  S.routeById = new Map(st.routes.map((r) => [r.id, r]));
}
/** Routes with their frame counts and mean log10 T_DA inside the time window. */
function routeRows() {
  const rows = okFrames().filter(inWindow);
  const counts = new Map(), logs = new Map();
  for (const r of rows) {
    counts.set(r[4], (counts.get(r[4]) || 0) + 1);
    if (!logs.has(r[4])) logs.set(r[4], []);
    logs.get(r[4]).push(Math.log10(r[2]));
  }
  const out = S.routesRanked.map((r) => ({ r, n: counts.get(r.id) || 0, mean: mean(logs.get(r.id) || []) }))
    .filter((x) => x.n > 0 || !S.window);
  out.sort((a, b) => b.n - a.n || S.rank.get(a.r.id) - S.rank.get(b.r.id));
  return { list: out, total: rows.length };
}

/* Aggregate jumps over a set of frames. Returns {edges: Map(key -> {...}),
 * nodes: Map(id -> weight), total, nFrames}. Keys are "a>b>code" with atom
 * ids, or residue keys at the residue level (code of the crossing step).
 * Per edge, step-cost statistics over the frames that used it and have step
 * costs (stepsOf): cs / cw is the (weighted) mean log10 eps, i.e. the log of
 * the geometric-mean eps; cmin / cmax its range; nc the number of such frames.
 * At the residue level an edge's cost is that of its crossing step (averaged
 * if a frame crosses the same way twice). */
function aggregate(rows, level, weight) {
  const edges = new Map(), nodes = new Map();
  let total = 0, nFrames = 0;
  for (const row of rows) {
    const p = S.state.paths[String(row[0])];
    if (!p) continue;
    const w = weight === "t2" ? (row[2] || 0) ** 2 : 1;
    total += w; nFrames += 1;
    const [ids, codes] = p;
    const sc = stepsOf(row[0]);
    const costs = sc && sc.c.length === ids.length - 1 ? sc.c : null;
    const seenNodes = new Set(), seenEdges = new Set(), frameCost = new Map();
    for (let k = 0; k < ids.length; k++) {
      const node = level === "atom" ? ids[k] : resKeyOf(ids[k]);
      if (!seenNodes.has(node)) { seenNodes.add(node); nodes.set(node, (nodes.get(node) || 0) + w); }
      if (k === 0) continue;
      const a = level === "atom" ? ids[k - 1] : resKeyOf(ids[k - 1]);
      const b = node;
      if (level === "residue" && a === b) continue;
      const key = `${a}>${b}>${codes[k]}`;
      if (costs) {
        const fc = frameCost.get(key) || [0, 0];
        fc[0] += costs[k - 1]; fc[1] += 1;
        frameCost.set(key, fc);
      }
      if (seenEdges.has(key)) continue;
      seenEdges.add(key);
      let e = edges.get(key);
      if (!e) {
        e = { a, b, code: codes[k], w: 0, n: 0, logs: [], cw: 0, cs: 0, nc: 0, cmin: Infinity, cmax: -Infinity };
        edges.set(key, e);
      }
      e.w += w; e.n += 1;
      if (row[2]) e.logs.push(Math.log10(row[2]));
    }
    for (const [key, [sum, n]] of frameCost) {
      const e = edges.get(key), c = sum / n;
      e.cw += w; e.cs += w * c; e.nc += 1;
      e.cmin = Math.min(e.cmin, c); e.cmax = Math.max(e.cmax, c);
    }
  }
  return { edges, nodes, total, nFrames };
}

// ------------------------------------------------------------------ header and summary

function renderHeader() {
  const st = S.state, p = st.progress, run = st.run;
  const report = isReport() || run.status === "finished";
  $("top").classList.toggle("report", report);
  $("brand-kind").textContent = isReport() ? "report" : "monitor";
  document.title = `ARIADNE ${isReport() ? "report" : "monitor"} · ${run.name}`;
  $("runname").textContent = `${run.name}  ·  ${run.donor || ""} → ${run.acceptor || ""}`;
  const status = run.status || p.status || "finished";
  $("status").textContent = status;
  $("status").className = "pill " + status;
  $("status").style.display = isReport() && status === "finished" ? "none" : "";

  const total = p.n_selected || st.frames.length || 1;
  const counts = { ok: 0, no_path: 0, error: 0 };
  for (const r of st.frames) counts[["ok", "no_path", "error"][r[3]]] += 1;
  // time span and sampling, for both the live monitor and a report
  const bits = [];
  bits.push(`${counts.ok} of ${total} frames with a path`);
  if (counts.no_path) bits.push(`${counts.no_path} without`);
  if (counts.error) bits.push(`${counts.error} failed`);
  const order = p.order || [];
  if (run.t0_ps != null && run.dt_ps != null && order.length) {
    const f0 = Math.min(...order), f1 = Math.max(...order);
    bits.push(`${(frameTime(f0) / 1000).toFixed(1)}–${(frameTime(f1) / 1000).toFixed(1)} ns`);
    if (order.length > 1) {
      const stride = (f1 - f0) / (order.length - 1);
      bits.push(`one frame per ${(stride * run.dt_ps).toFixed(stride * run.dt_ps < 10 ? 1 : 0)} ps`);
    }
  }
  $("runspan").textContent = bits.join(" · ");

  $("bar-ok").style.width = (100 * counts.ok / total) + "%";
  $("bar-nopath").style.width = (100 * counts.no_path / total) + "%";
  $("bar-err").style.width = (100 * counts.error / total) + "%";
  const done = counts.ok + counts.no_path + counts.error;
  let text = `${done} / ${total} done (${(100 * done / total).toFixed(1)}%)`;
  if (p.frame_seconds) {
    const secs = Object.values(p.frame_seconds);
    if (secs.length) text += ` · ${(secs.reduce((a, b) => a + b, 0) / secs.length).toFixed(1)} s per frame per worker`;
  }
  if (status === "running" && p.eta_seconds != null) text += ` · about ${fmtTime(p.eta_seconds)} left`;
  if (run.frame_order) text += ` · ${run.frame_order} order`;
  $("progresstext").textContent = text;
  const running = (p.workers || []).filter((w) => w.current_frame != null);
  $("workers").textContent = status === "running" && running.length
    ? `computing now: ${running.map((w) => "frame " + w.current_frame).join(", ")}` : "";
}

function tile(label, value, detail, title = "") {
  return `<div title="${esc(title)}"><small>${label}</small><b>${value}</b><small>${detail || ""}</small></div>`;
}

function renderSummary() {
  const st = S.state, s = st.stats || {};
  const box = $("summary");
  if (!s.n) { box.innerHTML = ""; $("summary-note").textContent = ""; return; }
  const c = s.ci95 || {};
  const withCi = (log, key) => `log₁₀ ${num(log)}` + (c[key] ? ` · 95% CI ${ci(c[key])}` : "");
  const tiles = [];
  tiles.push(tile("Typical coupling (geometric mean)", sci(s.geometric_mean_T), withCi(s.mean_log10_T, "mean_log10_T"),
    "10 to the mean of log10 T_DA: the coupling of a typical frame"));
  tiles.push(tile("Mean coupling ⟨T_DA⟩", sci(s.mean_T), withCi(s.log10_mean_T, "log10_mean_T")));
  tiles.push(tile("Rate-relevant ⟨T_DA²⟩", sci(s.mean_T2), withCi(s.log10_mean_T2, "log10_mean_T2"),
    "A nonadiabatic transfer rate is proportional to the mean of T_DA squared"));
  tiles.push(tile("Coherence ⟨T⟩²/⟨T²⟩", num(s.coherence), (c.coherence ? `95% CI ${ci(c.coherence)} · ` : "") + "1 = all frames alike"));
  tiles.push(tile("Spread between frames", `${num(s.sd_log10_T)} dex`,
    `SD of log₁₀ T_DA · top ${pct(s.top_share)} of frames carry ${pct(s.share_T2_top)} of ⟨T²⟩`));
  if (s.n_eff_block != null) {
    const lo = Math.min(s.n_eff_block, s.n_eff_sokal), hi = Math.max(s.n_eff_block, s.n_eff_sokal);
    tiles.push(tile("Independent samples", `≈ ${Math.round(lo)}–${Math.round(hi)}`,
      `of ${s.n} frames · τ_int ${num(s.tau_int_ns, 2)} ns`, "Block averaging (lower) and Sokal's autocorrelation time (higher)"));
  } else {
    tiles.push(tile("Frames with a path", `${s.n}`, `of ${s.n_selected} selected`));
  }
  const rda = daDistances();
  if (rda) tiles.push(tile("Donor–acceptor distance", `${num(rda.median, 1)} Å`, `median · 90% of frames ${num(rda.p05, 1)}–${num(rda.p95, 1)} Å`));
  else tiles.push(tile("Donor–acceptor distance", "–", st.has_coords ? "measuring…" : "needs stored coordinates"));
  const rr = S.routesRanked, nOk = okFrames().length || 1;
  const top10 = rr.slice(0, N_TOP_ROUTES).reduce((a, r) => a + r.count, 0);
  tiles.push(tile("Distinct routes", `${rr.length}`, rr.length
    ? `most frequent: ${pct(rr[0].count / nOk, 1)} of frames · top ${Math.min(N_TOP_ROUTES, rr.length)}: ${pct(top10 / nOk)}` : ""));
  box.innerHTML = tiles.join("");
  $("summary-note").textContent = s.series_note || blockWarning(s) || "";
}

/** When the standard error keeps growing at blocks longer than the bootstrap
 * blocks, those blocks do not cover the slowest correlations and the
 * intervals come out too narrow. Returns a warning, or null. */
const SEM_RISE = 1.2;
function blockWarning(s) {
  if (!s.block_sem || !s.ci95) return null;
  const at = s.block_sem.filter(([ns]) => ns <= s.block_ns + 1e-9);
  const last = s.block_sem[s.block_sem.length - 1];
  if (!at.length || last[0] <= s.block_ns) return null;
  const ref = at[at.length - 1];
  if (last[1] < SEM_RISE * ref[1]) return null;
  return `The standard error of mean log₁₀ T_DA is still rising beyond the ${s.block_ns} ns bootstrap blocks ` +
    `(${ref[1].toFixed(4)} at ${ref[0]} ns, ${last[1].toFixed(4)} at ${last[0]} ns), so the run has correlations slower than the blocks ` +
    `and the 95% intervals are likely too narrow, by about ×${(last[1] / ref[1]).toFixed(1)}. Longer blocks (--block-ns, up to a tenth of the run) give more honest intervals; longer sampling narrows them.`;
}

function daDistances() {
  const g = S.geometry;
  if (!g || !g.steps || !g.steps.frames) return null;
  const v = Object.values(g.steps.frames).map((x) => x.r_da).sort((a, b) => a - b);
  if (!v.length) return null;
  return { median: quantile(v, 0.5), p05: quantile(v, 0.05), p95: quantile(v, 0.95) };
}

// ------------------------------------------------------------------ strip

function renderStrip() {
  const canvas = $("strip"), st = S.state;
  const dpr = window.devicePixelRatio || 1;
  const W = canvas.clientWidth, H = canvas.clientHeight;
  canvas.width = W * dpr; canvas.height = H * dpr;
  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);
  const n = st.run.n_frames, barTop = 12, barH = H - 26;
  const cw = W / n;
  const byId = framesById();
  const selectedSet = new Set(st.progress.order || []);
  const logs = st.frames.filter((r) => r[2]).map((r) => Math.log10(r[2]));
  const lo = Math.min(...logs), hi = Math.max(...logs);
  const pending = getComputedStyle(document.documentElement).getPropertyValue("--pending");
  for (let f = 0; f < n; f++) {
    const row = byId.get(f);
    let colour;
    if (!row) colour = selectedSet.size && !selectedSet.has(f) ? "#f3f2ef" : pending;
    else if (row[3] === 1) colour = "#7d7d7d";
    else if (row[3] === 2) colour = "#c0392b";
    else if (S.stripColour === "coupling") colour = viridis((Math.log10(row[2]) - lo) / ((hi - lo) || 1));
    else colour = routeColour(row[4]);
    if (S.routeFilter != null && row && row[4] !== S.routeFilter) colour = "#ebe8e2";
    ctx.fillStyle = colour;
    ctx.fillRect(f * cw, barTop, Math.max(cw - (cw > 3 ? 0.5 : 0), 0.6), barH);
  }
  if (S.window && st.run.t0_ps != null) {
    const f0 = (S.window[0] - st.run.t0_ps) / st.run.dt_ps, f1 = (S.window[1] - st.run.t0_ps) / st.run.dt_ps;
    ctx.fillStyle = "rgba(180,82,12,0.13)";
    ctx.fillRect(f0 * cw, 2, (f1 - f0 + 1) * cw, H - 4);
  }
  if (isLive()) {
    ctx.fillStyle = "#b4520c";
    for (const w of st.progress.workers || []) {
      if (w.current_frame == null) continue;
      const x = (w.current_frame + 0.5) * cw;
      ctx.beginPath(); ctx.moveTo(x - 5, 1); ctx.lineTo(x + 5, 1); ctx.lineTo(x, 10); ctx.fill();
    }
  }
  if (S.selected != null) {
    const x = (S.selected + 0.5) * cw;
    ctx.fillStyle = "#111";
    ctx.fillRect(x - 1, barTop - 3, 2, barH + 6);
  }
  ctx.fillStyle = "#6b6b70"; ctx.font = "10px system-ui";
  const ticks = Math.max(2, Math.min(10, Math.floor(W / 90)));
  for (let i = 0; i <= ticks; i++) {
    const f = Math.round(i * (n - 1) / ticks);
    const t = frameTime(f);
    const label = t == null ? `${f}` : `${(t / 1000).toFixed(t < 10000 ? 1 : 0)} ns`;
    ctx.textAlign = i === 0 ? "left" : i === ticks ? "right" : "center";
    ctx.fillText(label, (f + 0.5) * cw, H - 2);
  }
  const colourBy = S.stripColour === "coupling" ? "log₁₀ T_DA (dark = weak, yellow = strong)"
    : `route (the ${ROUTE_COLOURS.length} most frequent; beige = all others)`;
  $("strip-hint").textContent = `One column per frame, coloured by ${colourBy}.` +
    (isLive() ? " Light grey: still to compute; dark grey: no path; red: error." : "") +
    " Click to select a frame; ← → step.";
}

function stripFrameAt(evt) {
  const canvas = $("strip"), rect = canvas.getBoundingClientRect();
  const f = Math.floor((evt.clientX - rect.left) / rect.width * S.state.run.n_frames);
  const computed = computedSorted();
  if (!computed.length) return null;
  let best = computed[0];
  for (const c of computed) if (Math.abs(c - f) < Math.abs(best - f)) best = c;
  return best;
}

// ------------------------------------------------------------------ frame info

function worstSteps(frame, k) {
  const sc = stepsOf(frame);
  if (!sc) return [];
  return sc.c.map((c, i) => ({ i: i + 1, c, r: sc.r[i] })).sort((a, b) => a.c - b.c).slice(0, k);
}
function stepText(p, s) {
  return `${atomLabel(p[0][s.i - 1])} → ${atomLabel(p[0][s.i])} (${TYPE_NAME[p[1][s.i]]}, ${num(s.r)} Å, log₁₀ ε ${num(s.c)})`;
}

function renderFrameInfo() {
  const box = $("frameinfo");
  if (S.selected == null) { box.textContent = "No frame selected yet."; return; }
  const row = framesById().get(S.selected);
  if (!row) { box.textContent = ""; return; }
  const status = ["", "no path", "error"][row[3]];
  const t = row[1] != null ? `${(row[1] / 1000).toFixed(2)} ns` : "";
  const route = S.routeById.get(row[4]);
  let html = `<b>Frame ${row[0]}</b> · ${t}` + (status ? ` · ${status}` : "");
  if (row[2]) html += ` · T_DA ${sci(row[2])} (log₁₀ ${num(Math.log10(row[2]))})`;
  const nOk = okFrames().length || 1;
  if (route) html += ` · <span class="sw" style="background:${routeColour(route.id)}"></span> route ${routeName(route.id)} <span class="muted">(${pct(route.count / nOk, 1)} of frames)</span>`;
  const p = S.state.paths[String(row[0])];
  const worst = worstSteps(row[0], 1)[0];
  if (p && worst) html += ` · weakest step: ${stepText(p, worst)}`;
  if (p) {
    const c = S.state.run.colors;
    const col = { c: c.covalent, h: c.hbond, t: c.through_space };
    const sc = stepsOf(row[0]);
    const parts = p[0].map((aid, k) => {
      const lab = esc(atomLabel(aid));
      if (k === 0) return lab;
      const cost = sc ? ` ${num(sc.r[k - 1])} Å ${num(sc.c[k - 1])}` : "";
      return `<span class="bt" style="background:${col[p[1][k]]}55">${BOND_NAME[p[1][k]].replace("_", "-")}${cost}</span>${lab}`;
    });
    html += `<details id="steps-details"${S.stepsOpen ? " open" : ""}><summary>Path: ${p[0].length} atoms, ${p[0].length - 1} steps` +
      (route ? ` · route ${esc(route.label)}` : "") + `</summary><div class="steps">${parts.join(" ")}</div></details>`;
  }
  box.innerHTML = html;
  const d = $("steps-details");
  if (d) d.addEventListener("toggle", () => { S.stepsOpen = d.open; });
}

// ------------------------------------------------------------------ graph layout

/** Residues to draw: those on at least GRAPH_MIN_SHARE of the shown paths,
 * plus every residue of the selected frame's path. */
function visibleResidues(rows) {
  const counts = new Map();
  for (const row of rows) {
    for (const r of new Set(S.state.paths[String(row[0])][0].map(resKeyOf))) counts.set(r, (counts.get(r) || 0) + 1);
  }
  const keep = new Set([...counts].filter(([, c]) => c >= GRAPH_MIN_SHARE * rows.length).map(([k]) => k));
  const p = S.selected != null ? S.state.paths[String(S.selected)] : null;
  if (p && S.mode === "frame") for (const a of p[0]) keep.add(resKeyOf(a));
  return { keep, hidden: counts.size - [...counts.keys()].filter((k) => keep.has(k)).length };
}

function layout(keep) {
  const st = S.state;
  const W = Math.max(600, $("graph").parentNode.clientWidth || 800);
  const atomsByRes = new Map();
  st.atoms.forEach((a, id) => {
    const k = `${a[4]}:${a[2]}`;
    if (!keep.has(k)) return;
    if (!atomsByRes.has(k)) atomsByRes.set(k, []);
    atomsByRes.get(k).push(id);
  });
  for (const ids of atomsByRes.values()) ids.sort((x, y) => (st.atom_x[x] || 0) - (st.atom_x[y] || 0));
  // Lanes left empty by hidden residues are closed up, keeping their order
  // (middle first, then alternately above and below).
  const residues = st.residues.filter((r) => keep.has(r.key));
  const used = [...new Set(residues.map((r) => r.lane))].sort((a, b) => Math.abs(a) - Math.abs(b) || b - a);
  const laneOf = new Map(used.map((l, i) => [l, i === 0 ? 0 : Math.ceil(i / 2) * (i % 2 ? 1 : -1)]));
  const maxLane = Math.max(1, ...[...laneOf.values()].map(Math.abs));
  const laneH = S.level === "atom" ? 100 : 62;
  const H = (2 * maxLane + 1) * laneH + 20;
  const boxes = new Map();
  const perLane = new Map();
  for (const r0 of residues) {
    const r = { ...r0, lane: laneOf.get(r0.lane) };
    const n = (atomsByRes.get(r.key) || []).length;
    const cols = n > 9 ? Math.ceil(n / 2) : n;
    const labelW = r.label.length * 6.4 + 14;
    const w = S.level === "atom" ? Math.max(58, cols * 21 + 14, labelW) : Math.max(40, labelW);
    const h = S.level === "atom" ? (n > 9 ? 58 : 44) : 16;
    const box = { key: r.key, r, w, h, n, cols, x: 0, y: H / 2 + r.lane * laneH - h / 2 };
    boxes.set(r.key, box);
    if (!perLane.has(r.lane)) perLane.set(r.lane, []);
    perLane.get(r.lane).push(box);
  }
  const margin = 16;
  let maxRight = W - margin;
  for (const list of perLane.values()) {
    list.sort((a, b) => a.r.x - b.r.x);
    let right = margin;
    for (const b of list) {
      b.x = Math.max(margin + b.r.x * (W - 2 * margin - b.w), right + 14);
      right = b.x + b.w;
    }
    maxRight = Math.max(maxRight, right + margin);
  }
  const atomPos = new Map();
  for (const b of boxes.values()) {
    const ids = atomsByRes.get(b.key) || [];
    ids.forEach((id, i) => {
      const row = b.n > 9 ? Math.floor(i / b.cols) : 0;
      const col = b.n > 9 ? i % b.cols : i;
      atomPos.set(id, { x: b.x + 14 + col * 21, y: b.y + (b.n > 9 ? 26 + row * 20 : 28) });
    });
  }
  return { W: maxRight, H, boxes, atomPos, atomsByRes };
}

function nodePoint(L, node) {
  if (S.level === "atom") return L.atomPos.get(node);
  const b = L.boxes.get(node);
  return b ? { x: b.x + b.w / 2, y: b.y + b.h / 2 } : null;
}

/* Quadratic Bézier of a drawn edge: {p, c, q} (start, control, end). */
function edgeGeom(L, e, bend) {
  const p = nodePoint(L, e.a), q = nodePoint(L, e.b);
  if (!p || !q) return null;
  const sameRes = S.level === "atom" && resKeyOf(e.a) === resKeyOf(e.b);
  if (sameRes && Math.abs(p.y - q.y) < 1) {
    return { p, q, c: { x: (p.x + q.x) / 2, y: p.y - 10 - Math.min(14, Math.abs(q.x - p.x) / 4) } };
  }
  const mx = (p.x + q.x) / 2, my = (p.y + q.y) / 2;
  const dx = q.x - p.x, dy = q.y - p.y, len = Math.hypot(dx, dy) || 1;
  // edges between atoms on one row bend more, so they do not run over the atoms
  // between them (upwards, away from the atom names; parallel edges keep their side)
  if (S.level === "atom" && Math.abs(dy) < 4) {
    const up = dx > 0 ? -1 : 1;
    bend = (bend < 0 ? -up : up) * (Math.abs(bend) < 1 ? 1.6 : Math.abs(bend) + 1.2);
  }
  const off = bend * Math.min(40, len / 5);
  return { p, q, c:{ x: mx - dy / len * off, y: my + dx / len * off } };
}

function edgePath(L, e, bend) {
  const g = edgeGeom(L, e, bend);
  return g && `M${g.p.x},${g.p.y} Q${g.c.x},${g.c.y} ${g.q.x},${g.q.y}`;
}

/* Midpoint of the curve, and the unit normal pointing to its outer (bulging) side. */
function edgeMid(g) {
  const m = { x: (g.p.x + 2 * g.c.x + g.q.x) / 4, y: (g.p.y + 2 * g.c.y + g.q.y) / 4 };
  let nx = g.c.x - m.x, ny = g.c.y - m.y;
  const n = Math.hypot(nx, ny);
  if (n < 0.5) {
    const dx = g.q.x - g.p.x, dy = g.q.y - g.p.y, len = Math.hypot(dx, dy) || 1;
    nx = dy / len; ny = -dx / len;
    if (ny > 0) { nx = -nx; ny = -ny; }
  } else { nx /= n; ny /= n; }
  return { m, n: { x: nx, y: ny }, len: Math.hypot(g.q.x - g.p.x, g.q.y - g.p.y) };
}

/* The same curve as two halves, so that marker-mid puts the arrow at its middle. */
function splitEdgePath(g) {
  const { m } = edgeMid(g);
  const c1 = { x: (g.p.x + g.c.x) / 2, y: (g.p.y + g.c.y) / 2 };
  const c2 = { x: (g.c.x + g.q.x) / 2, y: (g.c.y + g.q.y) / 2 };
  return `M${g.p.x},${g.p.y} Q${c1.x},${c1.y} ${m.x},${m.y} Q${c2.x},${c2.y} ${g.q.x},${g.q.y}`;
}

/** Bond-type dash pattern scaled with the stroke width (round caps for dots). */
function dashFor(code, w) {
  if (code === "h") return `${(1.6 * w).toFixed(1)} ${(2.2 * w).toFixed(1)}`;
  if (code === "t") return `0.01 ${(1.9 * w).toFixed(1)}`;
  return "";
}

function arrowMarker(defs, id, fill, size) {
  const m = el("marker", { id, viewBox: "0 0 10 10", refX: 5, refY: 5, markerUnits: "userSpaceOnUse",
    markerWidth: size, markerHeight: size, orient: "auto" }, defs);
  el("path", { d: "M1,1.2 L9,5 L1,8.8 Z", fill, stroke: "#1d1d1f", "stroke-width": 1.1, "stroke-linejoin": "round" }, m);
  return `url(#${id})`;
}

/* Rounded label with a leader line to (ax, ay), kept inside the drawing. */
function graphBadge(parent, L, ax, ay, x, y, text) {
  const g = el("g", { class: "badge" }, parent);
  const line = el("line", { x1: ax, y1: ay, stroke: "#67000d", "stroke-width": 1.2 }, g);
  const rect = el("rect", { rx: 4, fill: "#67000d" }, g);
  const t = txt(g, 0, 0, text, { "text-anchor": "middle", "dominant-baseline": "central", "font-size": 10.5, "font-weight": 600, fill: "#fff" });
  const w = (t.getComputedTextLength() || 6 * text.length) + 12, h = 17;
  x = Math.max(w / 2 + 2, Math.min(L.W - w / 2 - 2, x));
  y = Math.max(h / 2 + 2, Math.min(L.H - h / 2 - 2, y));
  t.setAttribute("x", x); t.setAttribute("y", y + 0.5);
  rect.setAttribute("x", x - w / 2); rect.setAttribute("y", y - h / 2);
  rect.setAttribute("width", w); rect.setAttribute("height", h);
  line.setAttribute("x2", x); line.setAttribute("y2", y);
  return g;
}

/* The selected frame's path at the current level. Atom level: every step.
 * Residue level: the steps whose atoms are in different residues (an
 * inter-residue edge is its crossing step), plus per residue the steps
 * inside it. */
function framePathAtLevel(frame) {
  const fs = frameSteps(frame);
  if (!fs) return null;
  const weakK = fs.weakest >= 0 ? fs.steps[fs.weakest].k : -1;
  const edges = [], intra = new Map(), nodes = new Set();
  for (const s of fs.steps) {
    const na = S.level === "atom" ? s.a : resKeyOf(s.a), nb = S.level === "atom" ? s.b : resKeyOf(s.b);
    nodes.add(na); nodes.add(nb);
    if (na === nb && S.level === "residue") {
      let r = intra.get(na);
      if (!r) { r = { n: 0, c: 0, codes: { c: 0, h: 0, t: 0 }, cByCode: { c: 0, h: 0, t: 0 }, steps: [] }; intra.set(na, r); }
      r.n += 1; r.codes[s.code] += 1; r.steps.push(s);
      if (s.c != null) { r.c += s.c; r.cByCode[s.code] += s.c; }
      continue;
    }
    edges.push({ ...s, na, nb, weakest: s.k === weakK });
  }
  return { fs, edges, intra, nodes, weakK, n: fs.n };
}

function stepTip(s, fp) {
  const head = `<b>${esc(atomLabel(s.a))} → ${esc(atomLabel(s.b))}</b> · ${TYPE_NAME[s.code]} · step ${s.k} of ${fp.n}` +
    (S.level === "residue" ? `<br>crossing step ${esc(resLabel(resKeyOf(s.a)))} → ${esc(resLabel(resKeyOf(s.b)))}` : "");
  if (s.c == null) return head + `<br><i>${esc(noCostReason(S.selected))}</i><br><i>click to highlight</i>`;
  return head +
    `<br>distance ${num(s.r)} Å` +
    `<br>ε = ${fmtEps(s.eps)} · log₁₀ ε = ${num(s.c, 3)}` +
    `<br>${s.share == null ? "–" : (100 * s.share).toFixed(1) + "%"} of log₁₀ T_DA (${num(fp.fs.total)})` +
    `<br>running log₁₀ T_DA after this step: ${num(s.run, 3)}` +
    (s.weakest ? `<br><b>bottleneck</b>: the most negative log₁₀ ε (smallest ε) on this path` : "") +
    `<br><i>click to highlight in the graph, staircase and 3D</i>`;
}

function renderGraph() {
  const svg = $("graph");
  svg.innerHTML = "";
  const st = S.state;
  const super_ = S.mode === "super";
  $("pathonly").disabled = super_;
  $("pathonly").checked = S.pathOnly;
  if (!st.residues.length) {
    txt(svg, 20, 40, "No pathway computed yet.", { fill: "#6b6b70" });
    $("graph-legend").innerHTML = "";
    return;
  }
  const rows = filteredFrames();
  const vis = visibleResidues(rows);
  const L = layout(vis.keep);
  svg.setAttribute("viewBox", `0 0 ${L.W} ${L.H}`);
  // A drawing that would shrink below 85 % is shown at full size in a
  // scrolling box instead, so that labels and numbers stay readable.
  const wrap = svg.parentNode, avail = wrap.clientWidth || L.W;
  const fitH = Math.min(620, Math.max(220, avail * L.H / L.W));
  const fits = Math.min(avail / L.W, fitH / L.H) >= 0.85;
  wrap.classList.toggle("graphscroll", !fits);
  svg.style.width = fits ? "" : L.W + "px";
  svg.style.height = (fits ? fitH : L.H) + "px";
  const defs = el("defs", {}, svg);
  const agg = aggregate(rows, S.level, S.weight);
  const ink = "#1d1d1f";
  const residue = S.level === "residue";

  const frameRow = S.selected != null ? framesById().get(S.selected) : null;
  const fp = !super_ && frameRow && st.paths[String(frameRow[0])] ? framePathAtLevel(frameRow[0]) : null;
  const costed = !!(fp && fp.fs.hasCosts);
  const pathOnly = !!(fp && S.pathOnly);
  const pathRes = new Set(fp ? fp.fs.steps.flatMap((s) => [resKeyOf(s.a), resKeyOf(s.b)]) : []);
  const pathAtoms = new Set(fp ? fp.fs.steps.flatMap((s) => [s.a, s.b]) : []);
  const hlKey = S.highlightEdge;
  const hlRes = hlKey ? hlKey.split(">").map(Number).map(resKeyOf).join(">") : null;

  // residue boxes (positions never depend on the toggle, so frames do not reflow)
  const labelJobs = [];
  for (const b of L.boxes.values()) {
    const onPath = pathRes.has(b.key);
    if (pathOnly && !onPath) continue;
    const g = el("g", {}, svg);
    const visits = residue ? (agg.nodes.get(b.key) || 0) / (agg.total || 1) : 0;
    el("rect", {
      x: b.x, y: b.y, width: b.w, height: b.h, rx: 7,
      fill: residue ? `rgba(29,29,31,${0.04 + 0.3 * visits})` : "#faf9f6",
      stroke: onPath && fp ? "#a9a59c" : "#cfccc5",
    }, g);
    // labels go on top of the edges, so the selected path never hides them
    labelJobs.push(() => {
      const lg = el("g", { "pointer-events": "none" }, svg);
      txt(lg, residue ? b.x + b.w / 2 : b.x + 7, residue ? b.y - 4 : b.y + 12, b.r.label, {
        "font-size": 11, "font-weight": 600, fill: "#333", "text-anchor": residue ? "middle" : "start", class: "lbl",
      });
    });
    g.addEventListener("mousemove", (evt) => {
      const n = agg.nodes.get(b.key);
      let html = `<b>${esc(b.r.label)}</b> (${esc(b.r.resname)} ${b.r.resid}, segid ${esc(b.r.segid)})` +
        (n ? `<br>on the path in ${(100 * n / agg.total).toFixed(1)}% of shown frames` : "");
      if (fp && residue && onPath) {
        const r = fp.intra.get(b.key);
        if (!r) html += `<br>frame ${S.selected}: no step inside this residue`;
        else {
          const kinds = ["c", "h", "t"].filter((c) => r.codes[c]).map((c) => `${r.codes[c]} ${TYPE_NAME[c]}`).join(", ");
          html += `<br>frame ${S.selected}: ${r.n} step(s) inside this residue (${kinds})`;
          if (costed) {
            if (r.codes.c) html += `<br>covalent steps inside: Σ log₁₀ ε = ${num(r.cByCode.c, 3)}`;
            if (r.codes.c !== r.n) html += `<br>all steps inside: Σ log₁₀ ε = ${num(r.c, 3)}`;
            html += ` (${fp.fs.total < 0 ? (100 * r.c / fp.fs.total).toFixed(1) : "–"}% of log₁₀ T_DA ${num(fp.fs.total)})`;
          }
        }
      }
      showTip(evt, html);
    });
    g.addEventListener("mouseleave", hideTip);
  }

  const edgeLayer = el("g", {}, svg);
  const maxW = Math.max(...[...agg.edges.values()].map((e) => e.w), 1e-300);

  const pairCount = new Map();
  const edges = [...agg.edges.values()].filter((e) => nodePoint(L, e.a) && nodePoint(L, e.b)).sort((x, y) => x.w - y.w);
  for (const e of edges) {
    const pk = [e.a, e.b].sort().join("|");
    const k = pairCount.get(pk) || 0;
    pairCount.set(pk, k + 1);
    e.bend = k === 0 ? 0.35 : (k % 2 ? -1 : 1) * (0.35 + 0.5 * Math.ceil(k / 2));
  }
  const superCosts = super_ && hasStepCosts();
  if (!pathOnly) {
    for (const e of edges) {
      const d = edgePath(L, e, e.bend);
      if (!d) continue;
      const frac = e.w / (agg.total || 1);
      const rel = e.w / maxW;
      const meanC = e.cw > 0 ? e.cs / e.cw : null;
      const key = residue ? null : `${e.a}>${e.b}`;
      const hl = residue ? hlRes === `${e.a}>${e.b}` : hlKey === key;
      if (super_) {
        const width = 1 + 6.5 * rel;
        const opacity = superCosts ? 0.25 + 0.75 * Math.sqrt(rel) : 0.1 + 0.9 * Math.sqrt(rel);
        if (hl) el("path", { d, fill: "none", stroke: HL, "stroke-width": width + 6, "stroke-linecap": "round" }, edgeLayer);
        if (superCosts) {
          // dark outline so the pale (cheap) end of the scale stays visible
          el("path", { d, fill: "none", stroke: ink, "stroke-opacity": opacity * 0.75, "stroke-width": width + 1.6,
            "stroke-dasharray": DASH[e.code] || "", "stroke-linecap": "round" }, edgeLayer);
        }
        el("path", {
          d, fill: "none", stroke: superCosts ? costColour(meanC) : ink,
          "stroke-opacity": superCosts ? Math.min(1, opacity + 0.2) : opacity, "stroke-width": width,
          "stroke-dasharray": DASH[e.code] || "", "stroke-linecap": "round",
        }, edgeLayer);
      } else {
        el("path", {
          d, fill: "none", stroke: hl ? HL : "#9b978f",
          "stroke-opacity": hl ? 1 : 0.12, "stroke-width": hl ? 2.5 : 1.2,
          "stroke-dasharray": DASH[e.code] || "", "stroke-linecap": "round",
        }, edgeLayer);
      }
      const hit = el("path", { d, fill: "none", stroke: "transparent", "stroke-width": 10 }, edgeLayer);
      if (key) hit.style.cursor = "pointer";
      hit.addEventListener("mousemove", (evt) => {
        const a = residue ? resLabel(e.a) : atomLabel(e.a);
        const b = residue ? resLabel(e.b) : atomLabel(e.b);
        let html = `<b>${esc(a)} → ${esc(b)}</b> · ${TYPE_NAME[e.code] || ""}` + (residue ? " (crossing step)" : "") +
          `<br>used in ${e.n} of ${agg.nFrames} shown frame(s) (${(100 * e.n / (agg.nFrames || 1)).toFixed(1)}%)` +
          (S.weight === "t2" ? `, ${(100 * frac).toFixed(1)}% of ΣT_DA²` : "");
        if (e.nc) {
          html += `<br>${S.weight === "t2" ? "T_DA²-weighted mean" : "mean"} log₁₀ ε when used: ${num(meanC, 3)}` +
            ` (geometric-mean ε ${fmtEps(10 ** meanC)})` +
            `<br>range ${num(e.cmin, 3)} to ${num(e.cmax, 3)} over ${e.nc} frame(s)` +
            (e.nc < e.n ? ` (no step costs for ${e.n - e.nc})` : "") +
            `<br><i>conditional on being used: frames that avoid this jump do not count</i>`;
        } else html += `<br>no per-step costs for these frames`;
        html += `<br>mean log₁₀ T_DA of those frames: ${e.logs.length ? num(mean(e.logs)) : "–"}` +
          (key ? "<br><i>click to highlight</i>" : "");
        showTip(evt, html);
      });
      hit.addEventListener("mouseleave", hideTip);
      if (key) hit.addEventListener("click", () => setHighlight(key));
    }
  }

  // the selected frame's path on top: colour and width by log10 eps, arrows donor → acceptor
  const labelLayer = el("g", {}, svg);
  const badges = [];
  if (fp) {
    const c = st.run.colors, vmd = { c: c.covalent, h: c.hbond, t: c.through_space };
    fp.edges.forEach((s, i) => {
      const ag = agg.edges.get(`${s.na}>${s.nb}>${s.code}`);
      const g = edgeGeom(L, { a: s.na, b: s.nb }, ag && ag.bend != null ? ag.bend : 0.35);
      if (!g) return;
      const w = costed ? costWidth(s.c) : 3.2;
      const colour = costed ? costColour(s.c) : vmd[s.code];
      const dash = costed ? dashFor(s.code, w) : (DASH[s.code] || "");
      const cap = s.code === "h" ? "butt" : "round";
      const d = splitEdgePath(g);
      const key = `${s.a}>${s.b}`;
      if (hlKey === key) el("path", { d, fill: "none", stroke: HL, "stroke-width": w + 8, "stroke-linecap": "round" }, edgeLayer);
      el("path", { d, fill: "none", stroke: ink, "stroke-width": w + 2.2, "stroke-linecap": cap, "stroke-dasharray": dash }, edgeLayer);
      const mid = edgeMid(g);
      const top = el("path", { d, fill: "none", stroke: colour, "stroke-width": w, "stroke-linecap": cap, "stroke-dasharray": dash }, edgeLayer);
      if (mid.len > 34) top.setAttribute("marker-mid", arrowMarker(defs, `garw${i}`, colour, 7 + 0.9 * w));
      const hit = el("path", { d, fill: "none", stroke: "transparent", "stroke-width": Math.max(10, w + 4) }, labelLayer);
      hit.style.cursor = "pointer";
      hit.addEventListener("mousemove", (evt) => showTip(evt, stepTip(s, fp)));
      hit.addEventListener("mouseleave", hideTip);
      hit.addEventListener("click", () => setHighlight(key));
      if (!costed) return;
      const off = w / 2 + 9;
      // residue level: numbers on near-horizontal edges go below, clear of the residue names above the boxes
      if (residue && mid.n.y < -0.7) { mid.n.x = -mid.n.x; mid.n.y = -mid.n.y; }
      if (s.weakest) {
        badges.push({ ax: mid.m.x + mid.n.x * w / 2, ay: mid.m.y + mid.n.y * w / 2,
          x: mid.m.x + mid.n.x * (off + 14), y: mid.m.y + mid.n.y * (off + 14), s });
      } else if (s.code !== "c" || residue) {
        txt(labelLayer, mid.m.x + mid.n.x * off, mid.m.y + mid.n.y * off, num(s.c), {
          "text-anchor": "middle", "dominant-baseline": "central", class: "costlabel",
          "font-size": 10, "font-weight": 600, fill: "#3a3733", "pointer-events": "none" });
      }
    });
    // residue level: a bottleneck inside a residue is marked on its box
    if (costed && residue && fp.weakK > 0 && !fp.edges.some((s) => s.weakest)) {
      const s = fp.fs.steps[fp.fs.weakest], b = L.boxes.get(resKeyOf(s.a));
      if (b) badges.push({ ax: b.x + b.w / 2, ay: b.y + b.h, x: b.x + b.w / 2, y: b.y + b.h + 16, s, inside: true });
    }
  }

  if (S.level === "atom") {
    for (const [id, p] of L.atomPos) {
      const on = pathAtoms.has(id);
      if (pathOnly && !on) continue;
      const frac = (agg.nodes.get(id) || 0) / (agg.total || 1);
      const g = el("g", {}, svg);
      el("circle", {
        cx: p.x, cy: p.y, r: on ? 5.5 : 4.5,
        fill: super_ ? `rgba(29,29,31,${0.12 + 0.88 * frac})` : (on ? ink : "#fff"),
        stroke: "#555", "stroke-width": 1,
      }, g);
      txt(g, p.x, p.y + 14, st.atoms[id][3], { "font-size": 7.5, "text-anchor": "middle", fill: on && fp ? ink : "#555", class: "atomname" });
      g.addEventListener("mousemove", (evt) => {
        let html = `<b>${esc(atomLabel(id))}</b><br>on the path in ${(100 * frac).toFixed(1)}% of shown frames`;
        if (fp && on) {
          const k = fp.fs.steps.findIndex((s) => s.b === id);
          const role = k < 0 ? "donor" : (k === fp.n - 1 ? "acceptor" : `atom ${k + 2} of ${fp.n + 1}`);
          html += `<br>frame ${S.selected}: ${role} on its best path`;
          if (k >= 0 && fp.fs.steps[k].run != null) html += `<br>running log₁₀ T_DA from the donor to here: ${num(fp.fs.steps[k].run, 3)}`;
        }
        showTip(evt, html);
      });
      g.addEventListener("mouseleave", hideTip);
    }
  }

  for (const job of labelJobs) job();
  for (const bd of badges) {
    const s = bd.s;
    const g = graphBadge(svg, L, bd.ax, bd.ay, bd.x, bd.y,
      `bottleneck${bd.inside ? " (inside)" : ""}: log₁₀ ε ${num(s.c)} · ${s.share == null ? "–" : (100 * s.share).toFixed(0) + "%"}`);
    g.addEventListener("mousemove", (evt) => showTip(evt, stepTip({ ...s, weakest: true }, fp)));
    g.addEventListener("mouseleave", hideTip);
    g.setAttribute("data-step", s.k);
    g.style.cursor = "pointer";
    g.addEventListener("click", () => setHighlight(`${s.a}>${s.b}`));
  }

  let info;
  if (super_) info = `Superimposed over ${rows.length} frame(s)`;
  else if (!fp) info = `Frame ${S.selected ?? "–"}: no path · ${rows.length} shown frame(s) in grey`;
  else {
    info = `Frame ${S.selected}: ${fp.n} steps` +
      (costed ? `, Σ log₁₀ ε = ${num(fp.fs.total)} = log₁₀ T_DA` : ", no per-step costs") +
      (pathOnly ? " · only this path shown" : ` · on top of all ${rows.length} shown frame(s) in grey`);
  }
  $("filterinfo").textContent = info + (super_ || !pathOnly ? filterText() : "") +
    (vis.hidden && (super_ || !pathOnly) ? ` · ${vis.hidden} residue(s) on fewer than ${pct(GRAPH_MIN_SHARE)} of these paths not drawn` : "") +
    (fits ? "" : " · large graph, drawn at full size: scroll to see all of it");
  // bring the selected frame's path into view once per selection, level and mode, if it is off screen
  const scrollKey = `${S.selected}|${S.level}|${S.mode}`;
  if (!fits && S.graphScrolledFor !== scrollKey) {
    S.graphScrolledFor = scrollKey;
    const pts = (fp ? [...fp.nodes] : []).map((n) => nodePoint(L, n)).filter(Boolean);
    if (!pts.length) pts.push({ x: L.W / 2, y: L.H / 2 });
    const x0 = Math.min(...pts.map((q) => q.x)), x1 = Math.max(...pts.map((q) => q.x));
    const y0 = Math.min(...pts.map((q) => q.y)), y1 = Math.max(...pts.map((q) => q.y));
    const seen = x0 >= wrap.scrollLeft && x1 <= wrap.scrollLeft + wrap.clientWidth &&
      y0 >= wrap.scrollTop && y1 <= wrap.scrollTop + wrap.clientHeight;
    if (!seen) {
      // a path wider or taller than the box: centre on its bottleneck, if it has one
      const bd = badges[0];
      const cx = x1 - x0 > wrap.clientWidth && bd ? bd.ax : (x0 + x1) / 2;
      const cy = y1 - y0 > wrap.clientHeight && bd ? bd.ay : (y0 + y1) / 2;
      wrap.scrollLeft = Math.max(0, cx - wrap.clientWidth / 2);
      wrap.scrollTop = Math.max(0, cy - wrap.clientHeight / 2);
    }
  }
  renderGraphLegend(super_, costed, superCosts, fp);
}

function renderGraphLegend(super_, costed, superCosts, fp) {
  const legend = $("graph-legend");
  legend.innerHTML = "";
  const cov = covalentCost();
  const add = (html, cls) => {
    const span = document.createElement("span");
    if (cls) span.className = cls;
    span.innerHTML = html;
    legend.appendChild(span);
  };
  if (costed || superCosts) {
    // colour bar over the fixed domain log10 eps 0 .. COST_FLOOR, eps underneath
    const w = 210, x0 = 10, x1 = w - 16;
    const X = (v) => x0 + (x1 - x0) * Math.max(COST_FLOOR, Math.min(0, v)) / COST_FLOOR;
    const stops = [0, 0.25, 0.5, 0.75, 1].map((t) => `<stop offset="${t}" stop-color="${costColour(t * COST_FLOOR)}"/>`).join("");
    const ticks = [0, -0.5, -1, -1.5, -2].map((v) => {
      const eps = { 0: "1", "-0.5": "0.32", "-1": "0.1", "-1.5": "0.032", "-2": "≤0.01" }[String(v)];
      return `<line x1="${X(v)}" y1="13" x2="${X(v)}" y2="25" stroke="#6b6b70"/>` +
        `<text x="${X(v)}" y="10" text-anchor="middle">${v === -2 ? "≤" + num(v, 0) : num(v, v % 1 ? 1 : 0)}</text>` +
        `<text x="${X(v)}" y="36" text-anchor="middle">${eps}</text>`;
    }).join("");
    const covMark = cov == null ? "" : `<path d="M${X(cov)},14 l-3.5,-4.5 h7 z" fill="#1d1d1f"><title>covalent step, log₁₀ ε_C = ${num(cov)}</title></path>`;
    add(`<span class="cbtitle">${super_ ? "mean log₁₀ ε<br>when used" : "step log₁₀ ε"}<br><span class="cbsub">ε</span></span>` +
      `<svg class="costbar" width="${w}" height="40"><defs><linearGradient id="graph-costgrad">${stops}</linearGradient></defs>` +
      `<rect x="${x0}" y="14" width="${x1 - x0}" height="10" fill="url(#graph-costgrad)" stroke="#cfccc5"/>${covMark}${ticks}</svg>`, "costbar-wrap");
  }
  const dashes = ["c", "h", "t"].map((code) =>
    `<span><svg width="34" height="10"><line x1="3" y1="5" x2="31" y2="5" stroke="#1d1d1f" stroke-width="2.5" stroke-linecap="round" stroke-dasharray="${DASH[code]}"/></svg> ${TYPE_NAME[code]}</span>`).join("");
  add(dashes, "dashes");
  add(`<span><svg width="26" height="10"><line x1="3" y1="5" x2="23" y2="5" stroke="${HL}" stroke-width="6" stroke-linecap="round"/></svg> highlighted step</span>`, "dashes");
  const residue = S.level === "residue";
  if (super_) {
    add(superCosts
      ? "Width = how often the jump is used. Colour = mean log₁₀ ε of the jump over the frames that use it " +
        "(the log of its geometric-mean ε; weighted by T_DA² when weight is T_DA²), on the same fixed scale as the selected-frame view; grey = no per-step costs." +
        (residue ? " Between residues, a jump is the step that crosses from one to the other." : "")
      : "Darker and thicker = jump used in more frames." + (hasStepCosts() ? "" : " " + esc(noCostReason(S.selected))), "legend-note");
  } else if (costed) {
    add("Colour and width = the step's log₁₀ ε on a fixed scale, the same in every run (dark and thick = weak link); arrows point donor → acceptor. " +
      `Numbers = log₁₀ ε of ${residue ? "each crossing step" : "each non-covalent step"}` +
      (residue || cov == null ? "" : ` (covalent steps, log₁₀ ε_C = ${num(cov)}, ▾ on the bar, are not labelled)`) + ". " +
      "<b>Bottleneck</b> = the step with the most negative log₁₀ ε (smallest ε) on this path; % = its share of log₁₀ T_DA = Σ log₁₀ ε." +
      (residue ? " An arrow between residues is the step that crosses between them; steps inside a residue are in its tooltip." : "") +
      (S.pathOnly ? "" : " Grey = every jump in the shown frames."), "legend-note");
  } else {
    add("Coloured = the selected frame's path (VMD colours); arrows point donor → acceptor" +
      (S.pathOnly ? "." : "; grey = every jump in the shown frames.") +
      (fp ? " " + esc(noCostReason(S.selected)) : ""), "legend-note");
  }
}

function setSeg(id, value) {
  $(id).querySelectorAll("button").forEach((x) => x.classList.toggle("on", x.dataset.v === value));
}

function filterText() {
  const bits = [];
  if (S.window) bits.push(`time ${(S.window[0] / 1000).toFixed(1)}–${(S.window[1] / 1000).toFixed(1)} ns`);
  if (S.routeFilter != null) bits.push(`route ${routeName(S.routeFilter)}`);
  return bits.length ? " · restricted to " + bits.join(", ") : "";
}

// ------------------------------------------------------------------ coupling over time

function renderCoupling() {
  const svg = $("coupling");
  svg.innerHTML = "";
  const st = S.state, s = st.stats || {};
  const rows = okFrames().filter((r) => r[1] != null).sort((a, b) => a[1] - b[1]);
  if (!rows.length) { emptyPlot(svg, "No coupling computed yet."); return; }
  const [W, H] = svgSize(svg, 260);
  const m = { l: 52, r: 12, t: 12, b: 40 };
  const t0 = st.run.t0_ps ?? 0, t1 = st.run.t0_ps != null ? st.run.t0_ps + (st.run.n_frames - 1) * st.run.dt_ps : 1;
  const ys = rows.map((r) => Math.log10(r[2]));
  const y0 = Math.floor(Math.min(...ys) * 2) / 2, y1 = Math.ceil(Math.max(...ys) * 2) / 2;
  const X = (t) => m.l + (t - t0) / ((t1 - t0) || 1) * (W - m.l - m.r);
  const Y = (v) => H - m.b - (v - y0) / ((y1 - y0) || 1) * (H - m.t - m.b);
  const ax = el("g", { class: "axis" }, svg);
  const ystep = niceStep(y1 - y0, 5);
  for (let v = Math.ceil(y0 / ystep) * ystep; v <= y1 + 1e-9; v += ystep) {
    el("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), "stroke-opacity": 0.5 }, ax);
    txt(ax, m.l - 5, Y(v) + 3, num(v, stepDecimals(ystep)), { "text-anchor": "end" });
  }
  const tstep = niceStep((t1 - t0) / 1000, Math.max(3, Math.floor(W / 80))) * 1000;
  for (let t = Math.ceil(t0 / tstep) * tstep; t <= t1 + 1e-6; t += tstep) {
    txt(ax, X(t), H - m.b + 15, (t / 1000).toFixed(stepDecimals(tstep / 1000)), { "text-anchor": "middle" });
  }
  txt(ax, (m.l + W - m.r) / 2, H - m.b + 32, "time (ns)", { "text-anchor": "middle" });
  yTitle(ax, H, m, "log₁₀ T_DA");
  if (S.window) el("rect", { x: X(S.window[0]), y: m.t, width: Math.max(1, X(S.window[1]) - X(S.window[0])), height: H - m.t - m.b, fill: "rgba(180,82,12,0.12)" }, svg);

  // geometric mean and its interval
  const ci95 = s.ci95 && s.ci95.mean_log10_T;
  if (ci95) el("rect", { x: m.l, width: W - m.l - m.r, y: Y(ci95[1]), height: Math.max(1, Y(ci95[0]) - Y(ci95[1])), fill: "rgba(180,82,12,0.18)" }, svg);
  if (s.mean_log10_T != null) {
    el("line", { x1: m.l, x2: W - m.r, y1: Y(s.mean_log10_T), y2: Y(s.mean_log10_T), stroke: "#b4520c", "stroke-width": 1.4, "stroke-dasharray": "5 3" }, svg);
  }

  const g = el("g", {}, svg);
  for (const r of rows) {
    const faded = S.routeFilter != null && r[4] !== S.routeFilter;
    const sel = r[0] === S.selected;
    el("circle", { cx: X(r[1]), cy: Y(Math.log10(r[2])), r: sel ? 5 : 2.2,
      fill: faded ? "#d8d5cf" : routeColour(r[4]), "fill-opacity": sel ? 1 : faded ? 0.35 : 0.42,
      stroke: sel ? "#111" : "none", "stroke-width": 1.5 }, g);
  }

  // running mean of log10 T_DA over block_ns, centred
  const half = (s.block_ns || 5) * 500;
  const pre = [0];
  for (const y of ys) pre.push(pre[pre.length - 1] + y);
  let lo = 0, hi = 0, d = "";
  rows.forEach((r, i) => {
    while (rows[lo][1] < r[1] - half) lo++;
    while (hi < rows.length && rows[hi][1] <= r[1] + half) hi++;
    const v = (pre[hi] - pre[lo]) / (hi - lo);
    d += `${i ? "L" : "M"}${X(r[1]).toFixed(1)},${Y(v).toFixed(1)}`;
  });
  el("path", { d, fill: "none", stroke: "#fff", "stroke-width": 4, "stroke-opacity": 0.8 }, svg);
  el("path", { d, fill: "none", stroke: "#1d1d1f", "stroke-width": 1.8 }, svg);
  if (s.mean_log10_T != null) {
    txt(svg, W - m.r - 4, Y(s.mean_log10_T) - 6, `geometric mean ${num(s.mean_log10_T)}`, { "text-anchor": "end", "font-size": 11, fill: "#b4520c", class: "lbl" });
  }
  $("coupling-hint").textContent = `Faint dots are frames (route colours); the black line is the running mean of log₁₀ T_DA over ${s.block_ns || 5} ns; ` +
    `the dashed line is the geometric mean${ci95 ? " with its 95% interval (band)" : ""}. Click a dot to select the frame; drag to restrict all views to a time window; double-click to clear.`;

  let start = null, rect = null;
  const toX = (evt) => { const bb = svg.getBoundingClientRect(); return (evt.clientX - bb.left) * W / bb.width; };
  const inv = (px) => t0 + (px - m.l) / (W - m.l - m.r) * (t1 - t0);
  svg.onpointerdown = (evt) => {
    start = toX(evt);
    rect = el("rect", { x: start, y: m.t, width: 0, height: H - m.t - m.b, fill: "rgba(180,82,12,0.18)" }, svg);
  };
  svg.onpointermove = (evt) => {
    if (start == null) {
      const t = inv(toX(evt));
      let best = null;
      for (const r of rows) if (!best || Math.abs(r[1] - t) < Math.abs(best[1] - t)) best = r;
      if (best) showTip(evt, `frame ${best[0]} · ${(best[1] / 1000).toFixed(2)} ns<br>log₁₀ T_DA ${num(Math.log10(best[2]))} · route ${routeName(best[4])}`);
      return;
    }
    const x = toX(evt);
    rect.setAttribute("x", Math.min(start, x)); rect.setAttribute("width", Math.abs(x - start));
  };
  svg.onpointerleave = hideTip;
  svg.onpointerup = (evt) => {
    if (start == null) return;
    const x = toX(evt);
    if (Math.abs(x - start) < 4) {
      const t = inv(x);
      let best = null;
      for (const r of rows) if (!best || Math.abs(r[1] - t) < Math.abs(best[1] - t)) best = r;
      start = null;
      if (best) select(best[0]);
    } else {
      S.window = [inv(Math.min(start, x)), inv(Math.max(start, x))];
      start = null;
      renderAll();
    }
  };
  svg.ondblclick = () => { S.window = null; renderAll(); };
}

// ------------------------------------------------------------------ routes

function routeTable(list, total, opts = {}) {
  let html = `<table class="t"><tr><th>#</th><th>route${S.window ? " (in the time window)" : ""}</th><th class="num">frames</th><th>share</th><th class="num" title="mean log10 T_DA of the route's frames">mean log₁₀ T_DA</th></tr>`;
  const maxShare = Math.max(...list.map((x) => x.n), 1) / (total || 1);
  for (const { r, n, mean: mlog } of list) {
    const share = n / (total || 1);
    html += `<tr class="route ${S.routeFilter === r.id ? "on" : ""}" data-id="${r.id}">` +
      `<td class="num"><span class="sw" style="background:${routeColour(r.id)}"></span> ${S.rank.get(r.id) + 1}</td>` +
      `<td>${esc(r.label)}</td><td class="num">${n}</td>` +
      `<td style="white-space:nowrap"><span class="share" style="width:${Math.round(60 * share / maxShare)}px;background:${routeColour(r.id)}"></span>${pct(share, 1)}</td>` +
      `<td class="num">${num(mlog)}</td></tr>`;
  }
  return html + "</table>";
}
function wireRouteRows(box) {
  box.querySelectorAll("tr.route").forEach((tr) => tr.addEventListener("click", () => {
    const id = Number(tr.dataset.id);
    S.routeFilter = S.routeFilter === id ? null : id;
    renderAll();
  }));
}

function renderTopRoutes() {
  const { list, total } = routeRows();
  const top = list.slice(0, N_TOP_ROUTES), rest = list.slice(N_TOP_ROUTES);
  const box = $("top-routes");
  if (!list.length) { box.innerHTML = "<p class='hint'>No path computed yet.</p>"; return; }
  let html = `<div class="scroll">${routeTable(top, total)}</div>`;
  if (rest.length) {
    const n = rest.reduce((a, x) => a + x.n, 0);
    html += `<div class="more">${rest.length} other routes, ${pct(n / (total || 1), 1)} of frames. <a id="all-routes">Show all routes</a></div>`;
  }
  if (S.routeFilter != null) html += `<div class="more">Views restricted to route ${routeName(S.routeFilter)}. <a id="clear-route">Show all frames</a></div>`;
  box.innerHTML = html;
  wireRouteRows(box);
  const a = $("all-routes"); if (a) a.onclick = () => setTab("routes");
  const c = $("clear-route"); if (c) c.onclick = () => { S.routeFilter = null; renderAll(); };
}

function renderRoutes() {
  const { list, total } = routeRows();
  const q = S.routeSearch.trim().toLowerCase();
  const shown = q ? list.filter((x) => x.r.label.toLowerCase().includes(q) || `#${S.rank.get(x.r.id) + 1}` === q) : list;
  const box = $("routes");
  const page = shown.slice(0, S.routesShown), more = shown.length - page.length;
  box.innerHTML = (q ? `<p class="hint">${shown.length} of ${list.length} routes contain “${esc(S.routeSearch)}”, ${pct(shown.reduce((a, x) => a + x.n, 0) / (total || 1), 1)} of frames.</p>` : "") +
    routeTable(page, total) +
    (more ? `<div class="more">${more} more route(s), ${pct(shown.slice(S.routesShown).reduce((a, x) => a + x.n, 0) / (total || 1), 1)} of frames. <a id="more-routes">Show ${Math.min(more, 100)} more</a></div>` : "");
  wireRouteRows(box);
  const a = $("more-routes");
  if (a) a.onclick = () => { S.routesShown += 100; renderRoutes(); };
  renderRouteRaster();
}

function renderRouteRaster() {
  const canvas = $("route-raster"), st = S.state;
  const top = S.routesRanked.slice(0, ROUTE_COLOURS.length);
  const hasOther = S.routesRanked.length > top.length;
  const dpr = window.devicePixelRatio || 1;
  const rowH = 11, nRows = top.length + (hasOther ? 1 : 0), labelW = 52;
  const H = nRows * rowH + 4, W = canvas.clientWidth;
  canvas.style.height = H + "px";
  canvas.width = W * dpr; canvas.height = H * dpr;
  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  const n = st.run.n_frames, cw = (W - labelW) / n;
  ctx.font = "10px system-ui"; ctx.textBaseline = "middle";
  for (let i = 0; i < nRows; i++) {
    ctx.fillStyle = "#f1efea";
    ctx.fillRect(labelW, i * rowH + 1, W - labelW, rowH - 2);
    ctx.fillStyle = "#6b6b70";
    ctx.fillText(i < top.length ? `#${i + 1}` : "others", 2, i * rowH + rowH / 2 + 1);
  }
  const idx = new Map(top.map((r, i) => [r.id, i]));
  for (const row of okFrames()) {
    const i = idx.has(row[4]) ? idx.get(row[4]) : (hasOther ? top.length : null);
    if (i == null) continue;
    ctx.fillStyle = routeColour(row[4]);
    ctx.fillRect(labelW + row[0] * cw, i * rowH + 1, Math.max(cw, 1), rowH - 2);
  }
  $("raster-caption").textContent = `When each route is used: one row per route (the ${top.length} most frequent, then all others together), one column per frame, time running left to right.`;
}

// ------------------------------------------------------------------ 3D

const V = { stage: null, comp: null, pathShape: null, ghostShape: null, driverShape: null,
  started: false, sceneLoaded: false, keyIndex: null, residues: null, frameShown: null, busy: false };

async function init3D() {
  if (V.started) return;
  const msg = $("viewer-msg");
  if (typeof NGL === "undefined") { msg.textContent = "3D viewer could not load."; return; }
  if (!S.state.has_coords) {
    msg.innerHTML = "No coordinates stored for this run.<br>New runs keep them automatically; for an older run use<br><code>ariadne coords RUNDIR</code>.";
    return;
  }
  V.started = true;
  const scene = await fetchScene();
  if (!scene) { msg.textContent = "No coordinates stored for this run yet."; V.started = false; return; }
  S.scene = scene;
  V.keyIndex = new Map(scene.keys.map((k, i) => [k, i]));
  V.residues = new Map();
  scene.keys.forEach((k, i) => {
    const rk = k.split(":").slice(0, 2).join(":");
    if (!V.residues.has(rk)) V.residues.set(rk, []);
    V.residues.get(rk).push(i);
  });
  V.stage = new NGL.Stage("viewer", { backgroundColor: "white", tooltip: true });
  window.addEventListener("resize", () => V.stage.handleResize());
  V.comp = await V.stage.loadFile(new Blob([scene.pdb], { type: "text/plain" }), { ext: "pdb", name: "scene" });
  if (V.comp.structure.atomCount !== scene.n_atoms) {
    msg.textContent = `3D scene mismatch (${V.comp.structure.atomCount} vs ${scene.n_atoms} atoms).`;
    return;
  }
  V.sceneLoaded = true;
  msg.textContent = "";
  await update3D(true);
}

function pathSceneIndices(frame) {
  const p = S.state.paths[String(frame)];
  if (!p) return null;
  return p[0].map((aid) => V.keyIndex.get(S.state.atoms[aid][0]));
}

function contextSelection(coords, pathIdx) {
  const R2 = (S.state.run.context_radius || 12) ** 2;
  const near = new Set();
  const pts = pathIdx.filter((i) => i != null).map((i) => [coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]]);
  for (const [rk, ids] of V.residues) {
    outer: for (const i of ids) {
      const x = coords[3 * i], y = coords[3 * i + 1], z = coords[3 * i + 2];
      for (const p of pts) {
        if ((x - p[0]) ** 2 + (y - p[1]) ** 2 + (z - p[2]) ** 2 <= R2) { near.add(rk); break outer; }
      }
    }
  }
  return near;
}

function indexSel(ids) { return ids.length ? "@" + ids.join(",") : "none"; }

async function update3D(recentre = false) {
  if (!V.sceneLoaded || S.selected == null || V.busy) return;
  if (S.tab !== "explorer") { V.frameShown = null; return; }
  V.busy = true;
  try {
    let frame = S.selected;
    let coords = await fetchCoords(frame);
    const msg = $("viewer-msg");
    let note = "";
    if (!coords && EMBED) {
      // A report keeps 3D for a subset of frames: show the nearest one, and say so.
      const near = nearestEmbedded(frame);
      if (near != null) {
        coords = await fetchCoords(near);
        note = `Frame ${frame} has no 3D in this report; showing frame ${near}.`;
        frame = near;
      }
    }
    if (!coords) {
      msg.textContent = `No coordinates for frame ${frame}.`;
      V.frameShown = S.selected;
      return;
    }
    msg.textContent = "";
    $("viewer-note").textContent = note;
    if (coords.length !== 3 * S.scene.n_atoms) return;
    V.comp.structure.updatePosition(coords);
    const pathIdx = pathSceneIndices(frame) || [];
    const near = contextSelection(coords, pathIdx);
    const pathRes = new Set(pathIdx.filter((i) => i != null).map((i) => S.scene.keys[i].split(":").slice(0, 2).join(":")));
    const ctxIdx = [], resIdx = [];
    for (const [rk, ids] of V.residues) {
      if (near.has(rk)) ctxIdx.push(...ids);
      if (pathRes.has(rk)) resIdx.push(...ids);
    }
    const resSet = new Set(resIdx);
    V.comp.removeAllRepresentations();
    V.comp.addRepresentation("cartoon", { sele: indexSel(ctxIdx), color: "#b9b6ae", opacity: 0.55, side: "front" });
    V.comp.addRepresentation("licorice", { sele: indexSel(resIdx), colorScheme: "element", radius: 0.12, opacity: 0.9 });
    V.comp.addRepresentation("line", { sele: indexSel(ctxIdx.filter((i) => !resSet.has(i))), colorValue: "#cfccc5", opacity: 0.35 });
    drawPathShape(coords, frame, pathIdx);
    await drawGhost();
    drawDriverShape(coords);
    V.comp.updateRepresentations({ position: true });
    if (recentre || V.frameShown == null) recentre3D(coords, pathIdx);
    V.frameShown = S.selected;
  } finally {
    V.busy = false;
    if (V.frameShown !== S.selected && S.tab === "explorer") setTimeout(() => update3D(), 0);
  }
}

function hexToRgb(hex) {
  const v = parseInt(hex.slice(1), 16);
  return [((v >> 16) & 255) / 255, ((v >> 8) & 255) / 255, (v & 255) / 255];
}

function drawPathShape(coords, frame, pathIdx) {
  if (V.pathShape) { V.stage.removeComponent(V.pathShape); V.pathShape = null; }
  const p = S.state.paths[String(frame)];
  if (!p) return;
  const c = S.state.run.colors, col = { c: c.covalent, h: c.hbond, t: c.through_space };
  const shape = new NGL.Shape("path");
  const radius = S.state.run.view_radius || 0.3;
  const pt = (i) => [coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]];
  for (let k = 1; k < pathIdx.length; k++) {
    const a = pathIdx[k - 1], b = pathIdx[k];
    if (a == null || b == null) continue;
    const key = `${p[0][k - 1]}>${p[0][k]}`;
    const hl = S.highlightEdge === key;
    shape.addCylinder(pt(a), pt(b), hexToRgb(hl ? HL : col[p[1][k]]), hl ? radius * 1.8 : radius,
      `${atomLabel(p[0][k - 1])} → ${atomLabel(p[0][k])} (${TYPE_NAME[p[1][k]]})`);
  }
  for (const i of pathIdx) if (i != null) shape.addSphere(pt(i), [0.25, 0.25, 0.25], radius * 1.25, S.scene.keys[i]);
  if (S.highlightEdge && !p[0].some((_, k) => k && `${p[0][k - 1]}>${p[0][k]}` === S.highlightEdge)) {
    const [ea, eb] = S.highlightEdge.split(">").map(Number);
    const ia = V.keyIndex.get(S.state.atoms[ea][0]), ib = V.keyIndex.get(S.state.atoms[eb][0]);
    if (ia != null && ib != null) dashed(shape, pt(ia), pt(ib), hexToRgb(HL), `${atomLabel(ea)} – ${atomLabel(eb)} (not used in this frame)`);
  }
  V.pathShape = V.stage.addComponentFromObject(shape);
  V.pathShape.addRepresentation("buffer");
}

function dashed(shape, a, b, rgb, label) {
  const n = 12;
  for (let i = 0; i < n; i += 2) {
    const s = i / n, e = (i + 1) / n;
    shape.addCylinder(a.map((v, k) => v + (b[k] - v) * s), a.map((v, k) => v + (b[k] - v) * e), rgb, 0.09, label);
  }
  const d = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
  shape.addText(a.map((v, k) => (v + b[k]) / 2), rgb, 1.2, `${d.toFixed(2)} Å`);
}

async function drawGhost() {
  if (V.ghostShape) { V.stage.removeComponent(V.ghostShape); V.ghostShape = null; }
  if (!$("ghost").checked) return;
  const rows = filteredFrames();
  const step = Math.max(1, Math.ceil(rows.length / 60));
  const shape = new NGL.Shape("ghost");
  for (let i = 0; i < rows.length; i += step) {
    const f = rows[i][0];
    const coords = await fetchCoords(f);
    if (!coords) continue;
    const idx = pathSceneIndices(f);
    const rgb = hexToRgb(routeColour(rows[i][4]));
    for (let k = 1; k < idx.length; k++) {
      const a = idx[k - 1], b = idx[k];
      if (a == null || b == null) continue;
      shape.addCylinder([coords[3 * a], coords[3 * a + 1], coords[3 * a + 2]],
        [coords[3 * b], coords[3 * b + 1], coords[3 * b + 2]], rgb, 0.06, `frame ${f}`);
    }
  }
  V.ghostShape = V.stage.addComponentFromObject(shape);
  V.ghostShape.addRepresentation("buffer", { opacity: 0.35 });
}

function drawDriverShape(coords) {
  if (V.driverShape) { V.stage.removeComponent(V.driverShape); V.driverShape = null; }
  if (!S.driver || !S.geometry || !S.geometry.measures) return;
  const m = S.geometry.measures.find((x) => x.id === S.driver);
  if (!m) return;
  let ka = m.a, kb = m.b;
  if (m.kind === "residue_pair") {
    const k = S.geometry.frames.indexOf(S.selected);
    if (k < 0) return;
    const pair = m.closest_atoms[k];   // array, or {position: pair} in a --compact export
    if (!pair) return;
    [ka, kb] = pair;
  }
  const ia = V.keyIndex.get(ka), ib = V.keyIndex.get(kb);
  if (ia == null || ib == null) return;
  const shape = new NGL.Shape("driver");
  const pt = (i) => [coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]];
  dashed(shape, pt(ia), pt(ib), [0.1, 0.45, 0.95], m.label);
  V.driverShape = V.stage.addComponentFromObject(shape);
  V.driverShape.addRepresentation("buffer");
}

function recentre3D(coords, pathIdx) {
  const pts = pathIdx.filter((i) => i != null);
  if (!pts.length) { V.stage.autoView(); return; }
  const c = [0, 1, 2].map((k) => pts.reduce((s, i) => s + coords[3 * i + k], 0) / pts.length);
  let r = 0;
  for (const i of pts) r = Math.max(r, Math.hypot(coords[3 * i] - c[0], coords[3 * i + 1] - c[1], coords[3 * i + 2] - c[2]));
  V.stage.viewerControls.center(new NGL.Vector3(...c));
  V.stage.viewerControls.distance(Math.max(28, r * 3.2));
}

// ------------------------------------------------------------------ VMD bridge

async function initVMD() {
  const btn = $("vmd");
  if (EMBED) { btn.style.display = "none"; $("vmdfollow-wrap").style.display = "none"; return; }
  try {
    S.vmd = await (await fetch("/api/vmd", { cache: "no-store" })).json();
  } catch (e) { S.vmd = { available: false, reason: "monitor not reachable" }; }
  btn.disabled = !S.vmd.available;
  btn.title = S.vmd.available ? "open the selected frame in a VMD window" : S.vmd.reason;
  if (!S.vmd.available) $("vmdmsg").textContent = "VMD: " + S.vmd.reason;
  btn.onclick = () => vmdGoto(true);
}
async function vmdGoto(force) {
  if (EMBED || !S.vmd || !S.vmd.available || S.selected == null) return;
  if (!force && !(S.vmdOpened && $("vmdfollow").checked)) return;
  $("vmdmsg").textContent = `VMD: going to frame ${S.selected} (the first launch loads frames and can take a minute)…`;
  const res = await (await fetch("/api/vmd/goto", { method: "POST", body: JSON.stringify({ frame: S.selected }) })).json();
  S.vmdOpened = res.ok;
  $("vmdmsg").textContent = res.ok ? `VMD: showing frame ${S.selected} (${res.frames_loaded} frames loaded)` : `VMD: ${res.error || res.reason || res.reply}`;
}

// ------------------------------------------------------------------ route switch drivers

async function refreshGeometry() {
  if (!S.state.has_coords) {
    $("drivers-note").textContent = "Needs stored coordinates (new runs keep them; for older runs: ariadne coords RUNDIR).";
    renderPane();
    return;
  }
  if (S.geometryVersion === S.state.version && S.geometry && S.geometry.status === "ok") return;
  const g = await fetchGeometry();
  if (g.status === "computing" || g.status === "updating") {
    $("drivers-note").textContent = "Measuring distances across frames…";
    setTimeout(refreshGeometry, 2500);
    if (g.status === "computing") return;
  }
  if (g.status === "no_coords") return;
  S.geometry = g;
  if (g.status === "ok") S.geometryVersion = S.state.version;
  renderSummary();
  renderFrameInfo();
  renderPane();
}

function comparisonName(c, nOk) {
  const versus = c.versus == null ? "all other frames" : `route ${routeName(c.versus)}`;
  return `Route ${routeName(c.route)} (${pct(c.n_route / nOk, 1)}) vs ${versus}`;
}

function ruleText(e) {
  return `${e.direction} than ${num(e.threshold)} Å`;
}

function renderDrivers() {
  const g = S.geometry;
  if (!g || !g.comparisons) return;
  const sel = $("comparison");
  const prev = sel.value;
  const nOk = g.frames.length || 1;
  sel.innerHTML = g.comparisons.map((c, i) => `<option value="${i}">${esc(comparisonName(c, nOk))}</option>`).join("");
  if (!g.comparisons.length) {
    $("drivers-note").textContent = `${g.frames.length} frames with coordinates.`;
    $("drivers-table").innerHTML = "<p class='hint'>Not enough frames on more than one route yet.</p>";
    $("driver-plot").innerHTML = ""; $("driver-caption").textContent = "";
    return;
  }
  sel.value = prev && Number(prev) < g.comparisons.length ? prev : String(S.comparison < g.comparisons.length ? S.comparison : 0);
  S.comparison = Number(sel.value);
  sel.onchange = () => { S.comparison = Number(sel.value); S.driver = null; renderDrivers(); };
  const comp = g.comparisons[S.comparison];
  const route = S.routeById.get(comp.route), versus = comp.versus == null ? null : S.routeById.get(comp.versus);
  $("drivers-note").innerHTML = `Distances that differ most between the frames of route ${routeName(comp.route)} (${comp.n_route} frames: ${esc(route ? route.label : "")}) ` +
    `and ${versus ? `route ${routeName(comp.versus)} (${comp.n_other} frames: ${esc(versus.label)})` : `the other ${comp.n_other} frames`}. ` +
    `Separation is the AUC: 0.5 = no difference, 1 = the distance alone tells the two groups apart. ${esc(g.note || "")}`;
  const byId = new Map(g.measures.map((m) => [m.id, m]));
  let html = "<table class='t'><tr><th>distance</th><th>separation</th><th class='num'>median, route</th><th class='num'>median, other</th><th>the route is taken when the distance is …</th></tr>";
  for (const e of comp.ranking) {
    const m = byId.get(e.id);
    html += `<tr class="route ${S.driver === e.id ? "on" : ""}" data-id="${esc(e.id)}"><td>${esc(m.label)}${m.kind === "jump" ? ` <span class="muted">(${TYPE_NAME[{ covalent: "c", hbond: "h", through_space: "t" }[m.bond_type]] || ""} jump)</span>` : ""}</td>` +
      `<td style="white-space:nowrap"><span class="aucbar" style="width:${Math.round((e.auc - 0.5) * 120)}px"></span>${num(e.auc)}</td>` +
      `<td class="num">${num(e.median_route)} Å</td><td class="num">${num(e.median_other)} Å</td>` +
      `<td>${ruleText(e)}<br><span class="muted">true in ${pct(e.sensitivity)} of route frames, ${pct(1 - e.specificity)} of other frames</span></td></tr>`;
  }
  $("drivers-table").innerHTML = html + "</table>";
  $("drivers-table").querySelectorAll("tr.route").forEach((tr) => tr.addEventListener("click", () => {
    S.driver = S.driver === tr.dataset.id ? null : tr.dataset.id;
    renderDrivers();
    if (V.sceneLoaded) fetchCoords(S.selected).then((c) => { if (c) drawDriverShape(c); });
  }));
  if (!S.driver || !comp.ranking.some((e) => e.id === S.driver)) S.driver = comp.ranking.length ? comp.ranking[0].id : null;
  renderDriverPlot(comp, byId.get(S.driver), comp.ranking.find((e) => e.id === S.driver));
}

function renderDriverPlot(comp, m, entry) {
  const svg = $("driver-plot");
  svg.innerHTML = "";
  if (!m || !entry) return;
  const g = S.geometry, vals = g.values[m.id];
  const [W, H] = svgSize(svg, 240);
  const mg = { l: 50, r: 10, t: 10, b: 40 };
  const v0 = Math.min(...vals), v1 = Math.max(...vals);
  const st = S.state, n = st.run.n_frames;
  const X = (f) => mg.l + f / Math.max(1, n - 1) * (W - mg.l - mg.r);
  const Y = (v) => H - mg.b - (v - v0) / ((v1 - v0) || 1) * (H - mg.t - mg.b);
  const ax = el("g", { class: "axis" }, svg);
  const ystep = niceStep(v1 - v0, 4);
  for (let v = Math.ceil(v0 / ystep) * ystep; v <= v1 + 1e-9; v += ystep) {
    el("line", { x1: mg.l, x2: W - mg.r, y1: Y(v), y2: Y(v), "stroke-opacity": 0.5 }, ax);
    txt(ax, mg.l - 4, Y(v) + 3, num(v, stepDecimals(ystep)), { "text-anchor": "end" });
  }
  const timeAxis = st.run.t0_ps != null && st.run.dt_ps != null;
  const target = Math.max(3, Math.min(8, Math.floor(W / 80)));
  if (timeAxis) {
    const t0 = frameTime(0) / 1000, t1 = frameTime(n - 1) / 1000, ts = niceStep(t1 - t0, target);
    for (let t = Math.ceil(t0 / ts) * ts; t <= t1 + 1e-9; t += ts) {
      txt(ax, X((t * 1000 - st.run.t0_ps) / st.run.dt_ps), H - mg.b + 15, t.toFixed(stepDecimals(ts)), { "text-anchor": "middle" });
    }
  } else {
    const fs = niceStep(n - 1, target);
    for (let f = 0; f <= n - 1; f += fs) txt(ax, X(f), H - mg.b + 15, String(f), { "text-anchor": "middle" });
  }
  txt(ax, (mg.l + W - mg.r) / 2, H - mg.b + 32, timeAxis ? "time (ns)" : "frame", { "text-anchor": "middle" });
  yTitle(ax, H, mg, "distance (Å)");
  el("line", { x1: mg.l, x2: W - mg.r, y1: Y(entry.threshold), y2: Y(entry.threshold), stroke: "#b4520c", "stroke-dasharray": "4 3" }, svg);
  g.frames.forEach((f, k) => {
    const r = g.routes[k];
    const inRoute = r === comp.route, inOther = comp.versus == null ? !inRoute : r === comp.versus;
    if (!inRoute && !inOther) return;
    el("circle", { cx: X(f), cy: Y(vals[k]), r: f === S.selected ? 4.5 : 2.2,
      fill: inRoute ? (routeColour(comp.route) === OTHER ? "#1d1d1f" : routeColour(comp.route)) : "#9a968e",
      "fill-opacity": inRoute ? 0.85 : 0.45, stroke: f === S.selected ? "#111" : "none" }, svg);
  });
  $("driver-caption").innerHTML = `<b>${esc(m.label)}</b>: in route ${routeName(comp.route)} frames (coloured) the median is ${num(entry.median_route)} Å, in the other frames (grey) ${num(entry.median_other)} Å. ` +
    `The dashed line at ${num(entry.threshold)} Å best separates them: the distance is ${entry.direction} than that in ${pct(entry.sensitivity)} of route frames ` +
    `and in ${pct(1 - entry.specificity)} of the others. Shown as a blue dashed line in 3D.`;
}

// ------------------------------------------------------------------ bottlenecks

function stepsStatus() {
  const box = $("steps-note");
  const g = S.geometry;
  box.className = "note wide";
  if (!S.state.has_coords) { box.textContent = "Step costs need stored coordinates (new runs keep them; for older runs: ariadne coords RUNDIR)."; return false; }
  if (!g || !g.steps) { box.textContent = "Reading step distances from the stored coordinates…"; return false; }
  if (g.steps.error) { box.textContent = `No step costs: ${g.steps.error}.`; return false; }
  const n = Object.keys(g.steps.frames).length;
  if (g.steps.failed.length) {
    box.textContent = `${g.steps.failed.length} frame(s) are left out: their step costs, rebuilt from the stored coordinates, do not add up to the plugin's log₁₀ T_DA ` +
      `within ${g.steps.tolerance} (first: frame ${g.steps.failed[0][0]}, ${g.steps.failed[0][1]}). The other ${n} frames agree.`;
  } else {
    box.className = "wide small muted";
    box.textContent = `Step costs log₁₀ ε are rebuilt from the stored coordinates with the run's decay parameters; for all ${n} frames they add up to the plugin's log₁₀ T_DA ` +
      `(largest difference ${g.steps.max_error.toExponential(1)}).`;
  }
  return n > 0;
}

function renderBottlenecks() {
  const ok = stepsStatus();
  if (!ok) {
    for (const id of ["stair"]) emptyPlot($(id), "No step costs.");
    for (const id of ["necks", "worst", "budget", "choke"]) $(id).innerHTML = "";
    $("stair-note").textContent = "";
    if (S.state.residues.length) renderChoke(); // needs paths only
    renderLinkMap();
    return;
  }
  renderStair();
  const rows = filteredFrames().filter((r) => stepsOf(r[0]));
  renderWorst(rows);
  renderBudget(rows);
  renderChoke();
  renderNodes();
  renderLinkMap();
}

function renderStair() {
  const svg = $("stair");
  svg.innerHTML = "";
  const p = S.selected != null ? S.state.paths[String(S.selected)] : null;
  const sc = S.selected != null ? stepsOf(S.selected) : null;
  if (!p || !sc) { emptyPlot(svg, "The selected frame has no step costs."); $("necks").innerHTML = ""; $("stair-note").textContent = ""; return; }
  const [W, H] = svgSize(svg, 320);
  const n = sc.c.length;
  const narrow = W < 560;
  const m = { l: 50, r: narrow ? 14 : 132, t: 14, b: 78 };
  const cum = [0];
  for (const c of sc.c) cum.push(cum[cum.length - 1] + c);
  const yMin = Math.min(...cum);
  const ystep = niceStep(-yMin, 5);
  const y0 = Math.floor(yMin / ystep) * ystep;
  const X = (k) => m.l + k / n * (W - m.l - m.r);
  const Y = (v) => m.t + (0 - v) / (0 - y0) * (H - m.t - m.b);
  const ax = el("g", { class: "axis" }, svg);

  // residue bands
  const resOf = p[0].map(resKeyOf);
  let start = 0, band = 0, lastLabelX = -1e9;
  const half = (X(1) - X(0)) / 2;
  for (let k = 1; k <= resOf.length; k++) {
    if (k < resOf.length && resOf[k] === resOf[start]) continue;
    const xa = Math.max(m.l, X(start) - half), xb = Math.min(W - m.r, X(k - 1) + half);
    if (band % 2 === 0) el("rect", { x: xa, y: m.t, width: Math.max(0, xb - xa), height: H - m.t - m.b, fill: "#f4f2ed" }, svg);
    const cx = (xa + xb) / 2;
    if (cx - lastLabelX >= 16) {   // 45° labels clear each other from about 15 px apart
      txt(ax, cx, H - m.b + 14, resLabel(resOf[start]), { "text-anchor": "end", transform: `rotate(-45 ${cx} ${H - m.b + 14})` });
      lastLabelX = cx;
    }
    band++; start = k;
  }
  for (let v = 0; v >= y0 - 1e-9; v -= ystep) {
    el("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), "stroke-opacity": 0.5 }, ax);
    txt(ax, m.l - 5, Y(v) + 3, num(v, stepDecimals(ystep)), { "text-anchor": "end" });
  }
  yTitle(ax, H, m, "log₁₀ T_DA so far");

  // treads and risers
  const worst = sc.c.map((c, i) => [c, i]).sort((a, b) => a[0] - b[0]).slice(0, 3).map((x) => x[1]);
  const keyOf = (k) => `${p[0][k - 1]}>${p[0][k]}`;
  const hlK = S.highlightEdge ? p[0].findIndex((_, k) => k > 0 && keyOf(k) === S.highlightEdge) : -1;
  if (hlK > 0) {
    // the step picked in the graph or here: a band behind it, the riser in the highlight colour
    const bw = Math.max(6, X(1) - X(0));
    el("rect", { x: X(hlK) - bw / 2, y: m.t, width: bw, height: H - m.t - m.b, fill: HL, "fill-opacity": 0.15 }, svg);
  }
  for (let k = 1; k <= n; k++) {
    el("line", { x1: X(k - 1), x2: X(k), y1: Y(cum[k - 1]), y2: Y(cum[k - 1]), stroke: "#9b978f", "stroke-width": 1.2 }, svg);
    const code = p[1][k];
    if (k === hlK) el("line", { x1: X(k), x2: X(k), y1: Y(cum[k - 1]), y2: Y(cum[k]), stroke: HL, "stroke-width": 9, "stroke-linecap": "round" }, svg);
    el("line", { x1: X(k), x2: X(k), y1: Y(cum[k - 1]), y2: Y(cum[k]), stroke: TYPE_COLOUR[code], "stroke-width": worst.includes(k - 1) ? 4 : 2.4, "stroke-linecap": "round" }, svg);
    const hit = el("rect", { x: X(k - 1) + (X(k) - X(k - 1)) / 2, y: m.t, width: Math.max(2, X(k) - X(k - 1)), height: H - m.t - m.b, fill: "transparent" }, svg);
    hit.style.cursor = "pointer";
    hit.addEventListener("mousemove", (evt) => showTip(evt,
      `<b>step ${k} of ${n}</b>: ${esc(atomLabel(p[0][k - 1]))} → ${esc(atomLabel(p[0][k]))}<br>${TYPE_NAME[code]}, ${num(sc.r[k - 1])} Å<br>` +
      `log₁₀ ε ${num(sc.c[k - 1])} (ε = ${(10 ** sc.c[k - 1]).toPrecision(2)}) · running total ${num(cum[k])}` +
      `<br><i>click to highlight in the graph and 3D</i>`));
    hit.addEventListener("mouseleave", hideTip);
    hit.addEventListener("click", () => setHighlight(keyOf(k)));
  }
  worst.forEach((i, j) => {
    const k = i + 1, cx = X(k) + 11, cy = Y((cum[k - 1] + cum[k]) / 2);
    el("circle", { cx, cy, r: 8, fill: "#1d1d1f" }, svg);
    txt(svg, cx, cy + 3.5, String(j + 1), { "text-anchor": "middle", "font-size": 10, "font-weight": 700, fill: "#fff" });
  });
  // narrow: the staircase descends to the right, so its top right corner is free
  txt(svg, narrow ? W - m.r : X(n) + 8, narrow ? m.t + 10 : Y(cum[n]) + 4, `${narrow ? "end: " : ""}log₁₀ T_DA = ${num(cum[n])}`,
    { "text-anchor": narrow ? "end" : "start", "font-size": 11, "font-weight": 600, class: "lbl" });
  // legend
  let lx = m.l;
  for (const code of ["c", "h", "t"]) {
    el("line", { x1: lx, x2: lx, y1: H - 12, y2: H - 2, stroke: TYPE_COLOUR[code], "stroke-width": 3 }, svg);
    const t = txt(svg, lx + 6, H - 3, TYPE_NAME[code], { "font-size": 11, fill: "#555" });
    lx += 16 + t.getComputedTextLength();
  }

  const total = cum[n];
  $("necks").innerHTML = worst.map((i) => {
    const k = i + 1, c = sc.c[i];
    return `<li><b>${esc(atomLabel(p[0][k - 1]))} → ${esc(atomLabel(p[0][k]))}</b>: ${TYPE_NAME[p[1][k]]} step of ${num(sc.r[i])} Å, ` +
      `log₁₀ ε = ${num(c)} (ε = ${(10 ** c).toPrecision(2)}), ${pct(c / total)} of this frame's decay</li>`;
  }).join("");
  const nc = [...p[1]].slice(1).filter((x) => x === "c").length;
  const covCost = sc.c.filter((_, i) => p[1][i + 1] === "c").reduce((a, b) => a + b, 0);
  $("stair-note").textContent = `Frame ${S.selected}: ${n} steps. Each covalent step costs log₁₀ ε_C = ${num(Math.log10(S.geometry.steps.params.epsc))}; ` +
    `the ${nc} covalent steps together cost ${num(covCost)}, ${pct(covCost / total)} of the decay.` +
    (hlK > 0 ? ` Highlighted: step ${hlK}, ${atomLabel(p[0][hlK - 1])} → ${atomLabel(p[0][hlK])}, log₁₀ ε ${num(sc.c[hlK - 1])}.`
      : S.highlightEdge ? " The highlighted step is not on this frame's path." : " Click a step to highlight it in the graph and 3D.");
}

function renderWorst(rows) {
  const groups = new Map();
  for (const row of rows) {
    const p = S.state.paths[String(row[0])], sc = stepsOf(row[0]);
    let w = 0;
    for (let i = 1; i < sc.c.length; i++) if (sc.c[i] < sc.c[w]) w = i;
    const a = p[0][w], b = p[0][w + 1], code = p[1][w + 1];
    const key = `${resKeyOf(a)}|${resKeyOf(b)}|${code}`;
    let gr = groups.get(key);
    if (!gr) { gr = { a: resKeyOf(a), b: resKeyOf(b), code, n: 0, cost: 0, r: 0, atoms: new Map() }; groups.set(key, gr); }
    gr.n++; gr.cost += sc.c[w]; gr.r += sc.r[w];
    const ak = `${S.state.atoms[a][3]} → ${S.state.atoms[b][3]}`;
    gr.atoms.set(ak, (gr.atoms.get(ak) || 0) + 1);
  }
  const list = [...groups.values()].sort((x, y) => y.n - x.n);
  if (!list.length) { $("worst").innerHTML = "<p class='hint'>No frames shown.</p>"; return; }
  let html = `<table class="t"><tr><th>weakest step</th><th>type</th><th class="num">frames</th><th class="num">mean log₁₀ ε</th><th class="num">mean R</th></tr>`;
  for (const gr of list.slice(0, 10)) {
    const atoms = [...gr.atoms.entries()].sort((x, y) => y[1] - x[1])[0][0];
    const label = gr.a === gr.b ? `within ${resLabel(gr.a)}` : `${resLabel(gr.a)} → ${resLabel(gr.b)}`;
    html += `<tr><td>${esc(label)}<br><span class="muted">mostly ${esc(atoms)}</span></td><td>${TYPE_NAME[gr.code]}</td>` +
      `<td class="num">${pct(gr.n / rows.length)}</td><td class="num">${num(gr.cost / gr.n)}</td><td class="num">${num(gr.r / gr.n)} Å</td></tr>`;
  }
  html += "</table>";
  if (list.length > 10) html += `<div class="more">${list.length - 10} other residue pairs, ${pct(list.slice(10).reduce((a, g) => a + g.n, 0) / rows.length)} of frames.</div>`;
  html += `<div class="more">Over ${rows.length} frame(s)${filterText()}.</div>`;
  $("worst").innerHTML = html;
}

function renderBudget(rows) {
  const share = { c: 0, h: 0, t: 0 }, count = { c: 0, h: 0, t: 0 }, cost = { c: 0, h: 0, t: 0 };
  let worst1 = 0, worst3 = 0;
  for (const row of rows) {
    const p = S.state.paths[String(row[0])], sc = stepsOf(row[0]);
    const total = sc.c.reduce((a, b) => a + b, 0);
    const per = { c: 0, h: 0, t: 0 };
    sc.c.forEach((c, i) => { const code = p[1][i + 1]; per[code] += c; count[code]++; cost[code] += c; });
    for (const k of ["c", "h", "t"]) share[k] += per[k] / total;
    const sorted = [...sc.c].sort((a, b) => a - b);
    worst1 += sorted[0] / total;
    worst3 += sorted.slice(0, 3).reduce((a, b) => a + b, 0) / total;
  }
  const n = rows.length || 1;
  let html = `<div class="stack">` + ["c", "h", "t"].map((k) =>
    `<span style="width:${(100 * share[k] / n).toFixed(2)}%;background:${TYPE_COLOUR[k]}" title="${TYPE_NAME[k]}: ${pct(share[k] / n)}"></span>`).join("") + `</div>`;
  html += `<table class="t"><tr><th>step type</th><th class="num">share of the decay</th><th class="num">steps per path</th><th class="num">mean log₁₀ ε per step</th></tr>`;
  for (const k of ["c", "h", "t"]) {
    html += `<tr><td><span class="sw" style="background:${TYPE_COLOUR[k]}"></span> ${TYPE_NAME[k]}</td><td class="num">${pct(share[k] / n)}</td>` +
      `<td class="num">${(count[k] / n).toFixed(1)}</td><td class="num">${count[k] ? num(cost[k] / count[k]) : "–"}</td></tr>`;
  }
  html += "</table>";
  html += `<p class="small">On average the weakest single step carries <b>${pct(worst1 / n)}</b> of a path's decay and the three weakest <b>${pct(worst3 / n)}</b>. ` +
    `A path whose decay is spread over many steps has no single bottleneck to remove.</p>`;
  html += `<div class="more">Over ${rows.length} frame(s)${filterText()}.</div>`;
  $("budget").innerHTML = html;
}

function renderChoke() {
  const rows = filteredFrames();
  const counts = new Map();
  let ends = new Set();
  for (const row of rows) {
    const ids = S.state.paths[String(row[0])][0];
    const res = new Set(ids.map(resKeyOf));
    ends.add(resKeyOf(ids[0])); ends.add(resKeyOf(ids[ids.length - 1]));
    for (const r of res) counts.set(r, (counts.get(r) || 0) + 1);
  }
  const n = rows.length || 1;
  const list = [...counts.entries()].filter(([k, c]) => !ends.has(k) && c / n >= CHOKE_SHOW).sort((a, b) => b[1] - a[1]);
  const nChoke = list.filter(([, c]) => c / n >= CHOKE_BAND).length;
  if (!list.length) { $("choke").innerHTML = `<p class="hint">No residue is on ${pct(CHOKE_SHOW)} or more of the paths shown.</p>`; return; }
  let html = list.map(([k, c]) => `<div class="oc"><span>${esc(resLabel(k))}</span><span class="t"><span class="f" style="width:${(100 * c / n).toFixed(1)}%"></span></span><span class="v">${pct(c / n)}</span></div>`).join("");
  html += `<div class="more">${nChoke} chokepoint residue(s) on ${pct(CHOKE_BAND)} or more of the paths; over ${rows.length} frame(s)${filterText()}.</div>`;
  $("choke").innerHTML = html;
}

// Per-residue / per-atom statistics from nodestats.py (whole run, not the
// time window or route filter: the intervals need the full series).
const NODES = { level: "res", sort: "use_t2" };
function renderNodes() {
  const box = $("nodes"), note = $("nodes-note");
  const ns = S.geometry && S.geometry.nodes;
  if (!ns || ns.error) { box.innerHTML = `<p class="hint">${ns ? esc(ns.error) : "Computing…"}</p>`; note.textContent = ""; return; }
  const table = NODES.level === "res" ? ns.residues : ns.atoms;
  const label = (k) => NODES.level === "res" ? resLabel(k) : atomLabel(+k);
  const desc = NODES.sort !== "worst";   // weakest step: most negative first
  const rows = Object.entries(table).sort((x, y) => {
    const a = x[1][NODES.sort], b = y[1][NODES.sort];
    if (a == null) return 1; if (b == null) return -1;
    return desc ? b - a : a - b;
  });
  const civ = (r, k, f) => {
    const c = r.ci95 && r.ci95[k];
    return c ? `<br><span class="muted ci">${f(c[0])} to ${f(c[1])}</span>` : "";
  };
  const p1 = (x) => pct(x, 0);
  const sg = (x) => (x > 0 ? "+" : "") + num(x);
  let html = `<table class="t nodes"><tr><th>${NODES.level === "res" ? "residue" : "atom"}</th>` +
    `<th class="num" title="share of frames whose best path visits it">on path</th>` +
    `<th class="num" title="share of Σ T_DA² (the rate) from frames whose path visits it">share of T_DA²</th>` +
    `<th class="num" title="share of T_DA² ÷ share of frames: above 1 = on the stronger-coupled paths">rate weight</th>` +
    `<th class="num" title="mean log₁₀ T_DA of frames visiting it minus frames not visiting it; an association in this trajectory, not the effect of a mutation">Δ log₁₀ T_DA</th>` +
    `<th class="num" title="share of frames whose weakest step has it at one end">at weakest step</th>` +
    `<th class="num" title="mean log₁₀ ε of the weakest step touching it, over the frames that visit it (conditional on being used)">weakest step when used</th>` +
    (NODES.level === "res" ? `<th class="num" title="mean summed log₁₀ ε of steps inside the residue, over frames that visit it">inside</th>` : "") + `</tr>`;
  for (const [k, r] of rows) {
    const w = r.use > 0 ? r.use_t2 / r.use : null;
    html += `<tr><td>${esc(label(k))}<br><span class="muted">${r.n_used} frames</span></td>` +
      `<td class="num">${p1(r.use)}${civ(r, "use", p1)}</td>` +
      `<td class="num">${p1(r.use_t2)}${civ(r, "use_t2", p1)}</td>` +
      `<td class="num">${w == null ? "–" : w.toFixed(2)}</td>` +
      `<td class="num">${r.delta == null ? "–" : sg(r.delta)}${civ(r, "delta", sg)}</td>` +
      `<td class="num">${p1(r.bottleneck)}${civ(r, "bottleneck", p1)}</td>` +
      `<td class="num">${num(r.worst)}</td>` +
      (NODES.level === "res" ? `<td class="num">${num(r.inside)}</td>` : "") + `</tr>`;
  }
  html += "</table>";
  box.innerHTML = rows.length ? html : `<p class="hint">Nothing besides the donor and acceptor.</p>`;
  const bits = [`Over all ${ns.n} frames with step costs; donor and acceptor residues (${ns.excluded_residues.map(resLabel).join(", ")}) and the end atoms are on every path and left out.`];
  if (ns.ci_note) bits.push(`No intervals: ${ns.ci_note}`);
  else bits.push(`95% intervals: circular moving-block bootstrap, ${ns.n_boot} resamples, blocks of ${ns.block_frames} frames (the run's block length), within this one trajectory; each row's interval is on its own, not corrected for the number of rows.` +
    (NODES.level === "atom" ? ` Atoms on fewer than ${pct(ns.atom_ci_min_use)} of paths have none.` : "") +
    ` Δ has no interval when fewer than ${ns.block_frames} frames (one block) are on either side.`);
  bits.push(`"When used" columns describe only the frames whose path chose it, so they lean towards the geometries that made it worth choosing. Δ is an association within this trajectory; the effect of a mutation needs the knockout scan or a mutant run.`);
  if (S.window || S.routeFilter != null) bits.push("This table ignores the time window and route filter.");
  note.textContent = bits.join(" ");
}

// ------------------------------------------------------------------ link map
// linkmap.json from `ariadne linkmap`: per residue pair, the strongest single
// pathcore edge between them in each frame (log10 eps), summarised over the run.

const LM_MIN = -2.5;    // colour floor for log10 eps (eps = 0.003)
const LM = { sel: null };
function lmStrength(le) {   // white (weak) -> dark blue (eps = 1)
  const t = Math.max(0, Math.min(1, (le - LM_MIN) / -LM_MIN));
  const a = [244, 247, 251], b = [8, 48, 107];
  const c = a.map((v, k) => Math.round(v + t * (b[k] - v)));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}
function lmUse(u) {         // white -> dark orange
  const t = Math.max(0, Math.min(1, Math.sqrt(u)));
  const a = [255, 245, 235], b = [166, 54, 3];
  const c = a.map((v, k) => Math.round(v + t * (b[k] - v)));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}
function lmAtom(key) { const [s, r, n] = key.split(":"); return `${resLabel(`${s}:${r}`)} ${n}`; }
function lmEps(le) { return (10 ** le).toPrecision(2); }
function lmTip(p) {
  const ci = p.ci95 && p.ci95.mean ? ` (95% CI ${num(p.ci95.mean[0])} to ${num(p.ci95.mean[1])})` : "";
  const ty = Object.entries(p.types).filter(([, v]) => v > 0).map(([k, v]) => `${TYPE_NAME[k]} ${pct(v)}`).join(", ");
  return `<b>${esc(resLabel(p.a))} – ${esc(resLabel(p.b))}</b><br>` +
    `linked in ${pct(p.linked)} of frames (${p.n_linked})<br>` +
    `strongest link, mean log₁₀ ε ${num(p.mean)}${ci} (geometric-mean ε ${lmEps(p.mean)})<br>` +
    `10–90% of frames: ${num(p.p10)} to ${num(p.p90)}<br>` +
    `type of the strongest link: ${ty}<br>` +
    `best path steps directly between them in ${pct(p.path)} of frames<br>` +
    `<i>click for the atom pairs</i>`;
}
function renderLinkMap() {
  const svg = $("linkmap"), note = $("linkmap-note"), lists = $("linkmap-lists"), detail = $("linkmap-detail");
  const lm = S.state.linkmap;
  svg.innerHTML = ""; lists.innerHTML = ""; detail.innerHTML = ""; $("linkmap-legend").innerHTML = "";
  if (!lm || lm.stale || lm.error) {
    svg.style.display = "none";
    note.textContent = lm && lm.stale ? `The link map is out of date: ${lm.stale}` :
      "No link map for this run. Make one with: ariadne linkmap RUNDIR (needs VMD, the topology and the trajectory; about two minutes per 1000 frames for a short path).";
    return;
  }
  svg.style.display = "";
  const res = lm.residues, n = res.length, at = new Map(res.map((r, i) => [r, i]));
  const pair = new Map(lm.pairs.map((p) => [`${p.a}|${p.b}`, p]));
  const lab = Math.min(110, 12 + 7 * Math.max(...res.map((r) => resLabel(r).length)));
  const cell = Math.max(9, Math.min(34, Math.floor((Math.min(svg.parentNode.clientWidth || 700, 760) - lab - 10) / n)));
  const W = lab + n * cell + 10, H = lab + n * cell + 10;
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  svg.setAttribute("width", W); svg.setAttribute("height", H);
  const fs = Math.max(8, Math.min(12, cell * 0.7));
  res.forEach((r, i) => {
    txt(svg, lab - 4, lab + i * cell + cell / 2 + fs / 3, resLabel(r), { "text-anchor": "end", "font-size": fs });
    const t = txt(svg, lab + i * cell + cell / 2 + fs / 3, lab - 4, resLabel(r), { "text-anchor": "start", "font-size": fs,
      transform: `rotate(-60 ${lab + i * cell + cell / 2 + fs / 3} ${lab - 4})` });
  });
  for (let i = 0; i < n; i++) {
    el("rect", { x: lab + i * cell, y: lab + i * cell, width: cell, height: cell, fill: "#e9e6df" }, svg);
    for (let j = 0; j < n; j++) {
      if (i === j) continue;
      const a = res[Math.min(i, j)], b = res[Math.max(i, j)];
      const p = pair.get(`${a}|${b}`);
      const x = lab + j * cell, y = lab + i * cell;
      if (!p) { el("rect", { x, y, width: cell, height: cell, fill: "#fff", stroke: "#f1efe9" }, svg); continue; }
      const upper = i < j;
      const fill = upper ? lmStrength(p.mean) : (p.path > 0 ? lmUse(p.path) : "#fff");
      const r = el("rect", { x, y, width: cell, height: cell, fill, stroke: "#fff", "stroke-width": 0.6 }, svg);
      if (upper && p.linked < 0.999) r.setAttribute("fill-opacity", (0.25 + 0.75 * p.linked).toFixed(2));
      if (LM.sel === `${a}|${b}`) { r.setAttribute("stroke", HL); r.setAttribute("stroke-width", 2); }
      r.style.cursor = "pointer";
      r.addEventListener("mousemove", (evt) => showTip(evt, lmTip(p)));
      r.addEventListener("mouseleave", hideTip);
      r.addEventListener("click", () => { LM.sel = LM.sel === `${a}|${b}` ? null : `${a}|${b}`; renderLinkMap(); });
    }
  }
  // legend
  const leg = $("linkmap-legend");
  const bar = (f, lo, hi, title, fmt) => {
    const stops = [...Array(11).keys()].map((k) => `<stop offset="${k * 10}%" stop-color="${f(lo + (hi - lo) * k / 10)}"/>`).join("");
    const id = "g" + Math.random().toString(36).slice(2, 8);
    return `<span>${title} <svg width="120" height="12"><defs><linearGradient id="${id}">${stops}</linearGradient></defs><rect width="120" height="10" fill="url(#${id})" stroke="#ccc"/></svg> ${fmt}</span>`;
  };
  leg.innerHTML = bar(lmStrength, LM_MIN, 0, "above: strongest link, mean log₁₀ ε", `${num(LM_MIN, 1)} (ε ${lmEps(LM_MIN)}) → 0 (ε 1); faded = not linked in every frame`) +
    bar(lmUse, 0, 1, "below: best path steps between them", "0 → 100% of frames");
  // selected pair: atom pairs
  if (LM.sel && pair.get(LM.sel)) {
    const p = pair.get(LM.sel);
    detail.innerHTML = `<h3>${esc(resLabel(p.a))} – ${esc(resLabel(p.b))}</h3><table class="t"><tr><th>atom pair giving the strongest link</th><th class="num">share of linked frames</th><th class="num">mean log₁₀ ε then</th></tr>` +
      p.atoms.map((x) => `<tr><td>${esc(lmAtom(x[0]))} – ${esc(lmAtom(x[1]))}</td><td class="num">${pct(x[2])}</td><td class="num">${num(x[3])}</td></tr>`).join("") +
      `</table><p class="small muted">${p.atoms.length < 3 ? "" : "Top three atom pairs. "}Linked in ${pct(p.linked)} of frames; on the best path in ${pct(p.path)}.</p>`;
  }
  // lists: strong links the path rarely takes, and weak links it relies on
  const name = (p) => `${esc(resLabel(p.a))} – ${esc(resLabel(p.b))}`;
  const nonCov = lm.pairs.filter((p) => p.types.c < 0.5);
  const spare = nonCov.filter((p) => p.linked >= 0.5 && p.path < 0.05).sort((x, y) => y.mean - x.mean).slice(0, 6);
  const relied = nonCov.filter((p) => p.path >= 0.2).sort((x, y) => x.mean - y.mean).slice(0, 6);
  const li = (p) => `<tr><td>${name(p)}</td><td class="num">${num(p.mean)}</td><td class="num">${pct(p.path)}</td></tr>`;
  const head = `<tr><th>pair</th><th class="num">mean log₁₀ ε</th><th class="num">on path</th></tr>`;
  lists.innerHTML =
    `<h3>Strong links the best path rarely takes</h3><p class="small muted">Linked in at least half the frames, on the best path in under 5%, strongest first; covalent pairs left out.</p>` +
    (spare.length ? `<table class="t">${head}${spare.map(li).join("")}</table>` : `<p class="hint">None.</p>`) +
    `<h3>Weak links the best path relies on</h3><p class="small muted">On the best path in at least 20% of frames, weakest first; covalent pairs left out.</p>` +
    (relied.length ? `<table class="t">${head}${relied.map(li).join("")}</table>` : `<p class="hint">None.</p>`);
  const bits = [`Over ${lm.n} frames; ${n} residues, ${lm.pairs.length} linked pairs.`,
    `Edges follow pathcore exactly (covalent ε ${lm.params.epsc}; H-bonds from VMD's measure hbonds ${S.state.run.params.hcut ?? 3} Å / ${S.state.run.params.hang ?? 30}°; through-space up to ${lm.params.tscut} Å; atoms within |DA|/2 + ${lm.params.procut} Å of the D–A midpoint), recomputed from the trajectory; all ${lm.check.steps} best-path steps match them.`,
    `"Mean log₁₀ ε" is over the frames in which the pair is linked at all (geometric-mean ε).`];
  if (lm.ci_note) bits.push(`No intervals: ${lm.ci_note}`);
  else bits.push(`95% intervals in the tooltip: circular moving-block bootstrap over ${lm.block_ns} ns blocks, ${lm.n_boot} resamples.`);
  bits.push("A strong link the path does not take is a possible alternative route; whether opening or closing it changes T_DA needs the knockout scan or a mutant run.");
  note.textContent = bits.join(" ");
}

// ------------------------------------------------------------------ statistics

function renderStatistics() {
  const s = S.state.stats || {};
  const box = $("stats-table");
  if (!s.n) { box.innerHTML = "<p class='hint'>No coupling computed yet.</p>"; emptyPlot($("hist"), ""); emptyPlot($("sem"), ""); emptyPlot($("dist"), ""); return; }
  const c = s.ci95 || {};
  const rowsHtml = [
    ["Frames with a path", `${s.n} of ${s.n_selected}`],
    ["Geometric mean of T_DA", `${sci(s.geometric_mean_T)} · log₁₀ ${num(s.mean_log10_T, 3)}`, ci(c.mean_log10_T, 3)],
    ["Median log₁₀ T_DA", num(s.median_log10_T, 3)],
    ["⟨T_DA⟩", `${sci(s.mean_T)} · log₁₀ ${num(s.log10_mean_T, 3)}`, ci(c.log10_mean_T, 3)],
    ["⟨T_DA²⟩", `${sci(s.mean_T2)} · log₁₀ ${num(s.log10_mean_T2, 3)}`, ci(c.log10_mean_T2, 3)],
    ["Coherence ⟨T_DA⟩²/⟨T_DA²⟩", num(s.coherence, 3), ci(c.coherence, 3)],
    ["Standard deviation of log₁₀ T_DA", `${num(s.sd_log10_T, 3)} dex`],
    [`Share of ⟨T_DA²⟩ from the strongest ${pct(s.top_share)} of frames`, pct(s.share_T2_top, 1)],
    ["Integrated autocorrelation time τ_int", s.tau_int_ns == null ? "–" : `${num(s.tau_int_ns, 3)} ns`],
    ["Independent samples, Sokal (n / 2τ_int)", s.n_eff_sokal == null ? "–" : Math.round(s.n_eff_sokal)],
    ["Independent samples, block averaging", s.n_eff_block == null ? "–" : `${Math.round(s.n_eff_block)} (blocks of ${num(s.block_for_n_eff_ns, 1)} ns)`],
    ["Mean log₁₀ T_DA, first and second half", s.first_half_mean_log10_T == null ? "–" : `${num(s.first_half_mean_log10_T, 3)} and ${num(s.second_half_mean_log10_T, 3)}`],
  ];
  let html = `<table class="t"><tr><th></th><th>value</th><th>95% interval</th></tr>`;
  for (const [k, v, i] of rowsHtml) html += `<tr><td>${k}</td><td>${v}</td><td>${i || ""}</td></tr>`;
  html += "</table>";
  html += s.ci95
    ? `<p class="small muted">Intervals: circular moving-block bootstrap of the frames in time order, blocks of ${s.block_ns} ns (${s.block_frames} frames), ${s.n_boot} resamples, seed ${s.seed}, percentile intervals. ` +
      `τ_int from Sokal's automatic window (c = ${s.sokal_c}). They describe sampling noise within this one trajectory, not differences between independent runs.</p>`
    : `<p class="small note">${esc(s.series_note || "No intervals.")}</p>`;
  const bw = blockWarning(s);
  if (bw) html += `<p class="small note">${esc(bw)}</p>`;
  if (s.first_half_mean_log10_T != null && c.mean_log10_T) {
    const halfWidth = (c.mean_log10_T[1] - c.mean_log10_T[0]) / 2;
    const drift = Math.abs(s.second_half_mean_log10_T - s.first_half_mean_log10_T);
    html += `<p class="small ${drift > 2 * halfWidth ? "note" : "muted"}">The two halves differ by ${num(drift, 3)} in mean log₁₀ T_DA, ` +
      `${drift > 2 * halfWidth ? "more than the width of the 95% interval: the run may still drift, so treat the intervals as too narrow." : "within the 95% interval."}</p>`;
  }
  box.innerHTML = html;
  renderHist(s);
  renderSem(s);
  renderDist();
}

function renderHist(s) {
  const svg = $("hist");
  svg.innerHTML = "";
  const ys = okFrames().map((r) => Math.log10(r[2]));
  const [W, H] = svgSize(svg, 250);
  const m = { l: 46, r: 22, t: 56, b: 40 };
  const lo = Math.min(...ys), hi = Math.max(...ys);
  const bw = niceStep(hi - lo, 30);
  const b0 = Math.floor(lo / bw) * bw, nb = Math.max(1, Math.ceil((hi - b0) / bw + 1e-9));
  const counts = new Array(nb).fill(0);
  for (const y of ys) counts[Math.min(nb - 1, Math.floor((y - b0) / bw))]++;
  const x0 = b0, x1 = Math.max(b0 + nb * bw, 0.5 * s.log10_mean_T2 + bw);
  const X = (v) => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r);
  const cmax = Math.max(...counts);
  const Y = (c) => H - m.b - c / cmax * (H - m.t - m.b);
  const ax = el("g", { class: "axis" }, svg);
  const xs = niceStep(x1 - x0, Math.max(3, Math.floor(W / 70)));
  for (let v = Math.ceil(x0 / xs) * xs; v <= x1 + 1e-9; v += xs) txt(ax, X(v), H - m.b + 15, num(v, stepDecimals(xs)), { "text-anchor": "middle" });
  txt(ax, (m.l + W - m.r) / 2, H - m.b + 32, "log₁₀ T_DA", { "text-anchor": "middle" });
  const cs = niceStep(cmax, 4);
  for (let c = 0; c <= cmax; c += cs) {
    el("line", { x1: m.l, x2: W - m.r, y1: Y(c), y2: Y(c), "stroke-opacity": 0.5 }, ax);
    txt(ax, m.l - 5, Y(c) + 3, String(c), { "text-anchor": "end" });
  }
  yTitle(ax, H, m, "frames");
  counts.forEach((c, i) => {
    if (c) el("rect", { x: X(b0 + i * bw) + 0.5, width: Math.max(1, X(b0 + (i + 1) * bw) - X(b0 + i * bw) - 1), y: Y(c), height: H - m.b - Y(c), fill: "#b9b5ad" }, svg);
  });
  const marks = [
    [s.mean_log10_T, "geometric mean", "#1d1d1f"],
    [s.log10_mean_T, "⟨T_DA⟩", "#1f77b4"],
    [0.5 * s.log10_mean_T2, "√⟨T_DA²⟩", "#b4520c"],
  ];
  marks.forEach(([v, label, colour], i) => {
    el("line", { x1: X(v), x2: X(v), y1: m.t - 42 + 14 * i, y2: H - m.b, stroke: colour, "stroke-width": 1.6 }, svg);
    const right = X(v) > W - 110;
    txt(svg, X(v) + (right ? -4 : 4), m.t - 44 + 14 * i, `${label} ${num(v)}`, { "font-size": 11, fill: colour, "text-anchor": right ? "end" : "start", class: "lbl" });
  });
}

function renderSem(s) {
  const svg = $("sem");
  if (!s.block_sem) { emptyPlot(svg, s.series_note || "Not available."); return; }
  svg.innerHTML = "";
  const [W, H] = svgSize(svg, 250);
  const m = { l: 58, r: 14, t: 14, b: 40 };
  const pts = s.block_sem;
  const lx0 = Math.log10(pts[0][0]), lx1 = Math.log10(pts[pts.length - 1][0]);
  const ymax = Math.max(...pts.map((p) => p[1])) * 1.15;
  const X = (ns) => m.l + (Math.log10(ns) - lx0) / ((lx1 - lx0) || 1) * (W - m.l - m.r);
  const Y = (v) => H - m.b - v / ymax * (H - m.t - m.b);
  const ax = el("g", { class: "axis" }, svg);
  const ys = niceStep(ymax, 4);
  for (let v = 0; v <= ymax + 1e-12; v += ys) {
    el("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), "stroke-opacity": 0.5 }, ax);
    txt(ax, m.l - 5, Y(v) + 3, v.toFixed(stepDecimals(ys)), { "text-anchor": "end" });
  }
  let lastX = -1e9;
  for (const [ns] of pts) {
    if (X(ns) - lastX < 26) continue;
    txt(ax, X(ns), H - m.b + 15, ns >= 1 ? String(ns) : ns.toFixed(1), { "text-anchor": "middle" });
    lastX = X(ns);
  }
  txt(ax, (m.l + W - m.r) / 2, H - m.b + 32, "block length (ns, log scale)", { "text-anchor": "middle" });
  yTitle(ax, H, m, "SEM of log₁₀ T_DA");
  const bx = X(s.block_ns);
  if (s.block_ns >= pts[0][0] && s.block_ns <= pts[pts.length - 1][0]) {
    el("line", { x1: bx, x2: bx, y1: m.t, y2: H - m.b, stroke: "#b4520c", "stroke-dasharray": "4 3" }, svg);
    txt(svg, bx - 4, m.t + 10, `bootstrap blocks, ${s.block_ns} ns`, { "font-size": 11, fill: "#b4520c", "text-anchor": "end", class: "lbl" });
  }
  el("path", { d: pts.map((p, i) => `${i ? "L" : "M"}${X(p[0])},${Y(p[1])}`).join(""), fill: "none", stroke: "#1d1d1f", "stroke-width": 1.6 }, svg);
  for (const [ns, v] of pts) {
    const c = el("circle", { cx: X(ns), cy: Y(v), r: 3.5, fill: "#1d1d1f" }, svg);
    c.addEventListener("mousemove", (evt) => showTip(evt, `blocks of ${ns} ns: SEM ${v.toFixed(4)}`));
    c.addEventListener("mouseleave", hideTip);
  }
}

function renderDist() {
  const svg = $("dist");
  const g = S.geometry;
  if (!g || !g.steps || !g.steps.frames || !Object.keys(g.steps.frames).length) {
    emptyPlot(svg, S.state.has_coords ? "Measuring distances…" : "Needs stored coordinates.");
    $("dist-caption").textContent = "";
    return;
  }
  svg.innerHTML = "";
  const byId = framesById();
  const pts = Object.entries(g.steps.frames).map(([f, v]) => {
    const row = byId.get(Number(f));
    return row && row[2] ? [v.r_da, Math.log10(row[2]), row] : null;
  }).filter(Boolean);
  const [W, H] = svgSize(svg, 250);
  const m = { l: 52, r: 14, t: 14, b: 40 };
  const xs = pts.map((p) => p[0]), ys = pts.map((p) => p[1]);
  const xa = Math.min(...xs), xb = Math.max(...xs), ya = Math.min(...ys), yb = Math.max(...ys);
  const padx = (xb - xa) * 0.05 || 0.5, pady = (yb - ya) * 0.05 || 0.5;
  const x0 = xa - padx, x1 = xb + padx, y0 = ya - pady, y1 = yb + pady;
  const X = (v) => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r);
  const Y = (v) => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
  const ax = el("g", { class: "axis" }, svg);
  const xst = niceStep(x1 - x0, Math.max(3, Math.floor(W / 70)));
  for (let v = Math.ceil(x0 / xst) * xst; v <= x1 + 1e-9; v += xst) txt(ax, X(v), H - m.b + 15, num(v, stepDecimals(xst)), { "text-anchor": "middle" });
  txt(ax, (m.l + W - m.r) / 2, H - m.b + 32, "donor–acceptor distance (Å)", { "text-anchor": "middle" });
  const yst = niceStep(y1 - y0, 5);
  for (let v = Math.ceil(y0 / yst) * yst; v <= y1 + 1e-9; v += yst) {
    el("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), "stroke-opacity": 0.5 }, ax);
    txt(ax, m.l - 5, Y(v) + 3, num(v, stepDecimals(yst)), { "text-anchor": "end" });
  }
  yTitle(ax, H, m, "log₁₀ T_DA");
  for (const [x, y, row] of pts) {
    el("circle", { cx: X(x), cy: Y(y), r: row[0] === S.selected ? 4.5 : 2.2, fill: routeColour(row[4]),
      "fill-opacity": row[0] === S.selected ? 1 : 0.45, stroke: row[0] === S.selected ? "#111" : "none" }, svg);
  }
  // ordinary least squares, log10 T_DA on distance
  const mx = mean(xs), my = mean(ys);
  let sxy = 0, sxx = 0, syy = 0;
  for (let i = 0; i < xs.length; i++) { sxy += (xs[i] - mx) * (ys[i] - my); sxx += (xs[i] - mx) ** 2; syy += (ys[i] - my) ** 2; }
  if (sxx > 0 && syy > 0 && pts.length > 2) {
    const slope = sxy / sxx, icpt = my - slope * mx, r = sxy / Math.sqrt(sxx * syy);
    el("line", { x1: X(x0), x2: X(x1), y1: Y(icpt + slope * x0), y2: Y(icpt + slope * x1), stroke: "#b4520c", "stroke-width": 1.6 }, svg);
    $("dist-caption").textContent = `Least-squares slope ${num(slope, 3)} log₁₀ units per Å (Pearson r = ${num(r)}, ${pts.length} frames); ` +
      `written as T_DA² ∝ exp(−βR) this is β = ${num(-2 * Math.LN10 * slope)} Å⁻¹. Frames are correlated in time, so r describes this run and is not a significance test.`;
  } else {
    $("dist-caption").textContent = "";
  }
}

// ------------------------------------------------------------------ run details

const PARAM_INFO = {
  donor: "donor selection", acceptor: "acceptor selection", bridge: "atoms paths may use",
  npaths: "paths kept per frame", epsc: "decay per covalent bond, ε_C",
  epsh: "H-bond prefactor, ε_HB = epsh·exp(−exph(R−r0h))", exph: "H-bond decay constant (Å⁻¹)", r0h: "H-bond reference distance (Å)",
  epsts: "through-space prefactor, ε_TS = epsts·exp(−expts(R−r0ts))", expts: "through-space decay constant (Å⁻¹)", r0ts: "through-space reference distance (Å)",
  withh: "0: hydrogens stripped and H-bonds searched (H-bond steps possible); 1: no H-bond steps",
  // hcut, hang, tscut, procut, cda: see the Pathways plugin documentation
};

function kvTable(rows) {
  return `<table class="t">${rows.map(([k, v, d]) => `<tr><td>${esc(k)}</td><td><code>${esc(v)}</code>${d ? `<br><span class="muted">${esc(d)}</span>` : ""}</td></tr>`).join("")}</table>`;
}

function renderDetails() {
  const run = S.state.run, p = run.params || {}, d = run.details || {}, s = S.state.stats || {};
  $("params").innerHTML = Object.keys(p).length
    ? kvTable(Object.entries(p).map(([k, v]) => [k, v, PARAM_INFO[k] || ""]))
    : "<p class='hint'>run.json records no parameters.</p>";
  const prov = [];
  const add = (k, v) => { if (v != null && v !== "") prov.push([k, typeof v === "object" ? JSON.stringify(v) : String(v)]); };
  add("tool", d.tool); add("plugin", d.plugin); add("VMD", d.vmd); add("pathcore", d.pathcore);
  if (d.prmtop) { add("topology", d.prmtop.path); add("topology sha256", d.prmtop.sha256); }
  if (d.trajectory) {
    add("trajectory", d.trajectory.path);
    add("trajectory frames", d.trajectory.n_frames);
    add("trajectory time", d.trajectory.first_time_ps != null ? `${d.trajectory.first_time_ps}–${d.trajectory.last_time_ps} ps` : null);
    add("trajectory size", d.trajectory.bytes != null ? `${(d.trajectory.bytes / 1e9).toFixed(2)} GB, modified ${d.trajectory.mtime}` : null);
  }
  add("frames requested", d.frames_requested); add("frame order", d.frame_order); add("workers", d.workers);
  add("water", d.include_water == null ? null : d.include_water ? "included" : "left out"); add("bridge used", d.effective_bridge);
  add("started", d.started_at); add("written", d.written_at);
  const aliases = Object.entries(run.aliases || {});
  if (aliases.length) add("display names", aliases.map(([k, v]) => `${k} = ${v}`).join(", "));
  add("atom_index in paths.csv", p.withh === 0
    ? "index within the plugin's pruned subsystem, hydrogens removed (withh = 0); not a topology index"
    : "index within the plugin's pruned subsystem; not a topology index");
  $("prov").innerHTML = prov.length ? kvTable(prov) : "<p class='hint'>run.json records no provenance.</p>";
  $("methods").textContent = methodsText(run, p, d, s);
  $("inputfile").textContent = run.input_file || "(not recorded)";
  $("copy-methods").onclick = async () => {
    const t = $("methods").textContent;
    try { await navigator.clipboard.writeText(t); $("copy-methods").textContent = "copied"; }
    catch (e) {
      const r = document.createRange(); r.selectNodeContents($("methods"));
      const sel = window.getSelection(); sel.removeAllRanges(); sel.addRange(r);
      $("copy-methods").textContent = "selected: press Ctrl+C";
    }
    setTimeout(() => { $("copy-methods").textContent = "copy"; }, 2500);
  };
}

function methodsText(run, p, d, s) {
  const parts = [];
  const nt = d.trajectory && d.trajectory.n_frames;
  const span = run.t0_ps != null && nt ? ` (${(run.t0_ps / 1000).toFixed(1)}–${((run.t0_ps + (nt - 1) * run.dt_ps) / 1000).toFixed(1)} ns)` : "";
  parts.push(`Electron tunnelling pathways from the donor (${p.donor}) to the acceptor (${p.acceptor}) were computed with the Pathways model ` +
    `(${d.plugin || "Pathways plugin"} for VMD${vmdVersion(d.vmd)}), driven by ARIADNE, for ${s.n_selected ?? "?"} frames of the MD trajectory${span}.`);
  if (p.epsc != null) {
    parts.push(`Each covalent bond contributes a decay factor ε_C = ${p.epsc}; a hydrogen-bond step of length R contributes ε_HB = ${p.epsh}·exp[−${p.exph}(R − ${p.r0h ?? "?"})], ` +
      `and a through-space jump ε_TS = ${p.epsts}·exp[−${p.expts}(R − ${p.r0ts ?? "?"})] (R in Å). ` +
      (p.withh === 0 ? "Hydrogens were stripped and hydrogen bonds searched (withh = 0)" : "No hydrogen-bond steps were considered (withh = 1)") +
      `${d.include_water === false ? "; water was left out" : ""}; ` +
      `the coupling of a frame, T_DA, is the product of the factors along its best path.`);
  }
  if (s.n) {
    let t = `Over the ${s.n} frames with a path we report the geometric mean of T_DA (${sciPlainText(s.geometric_mean_T)}), ⟨T_DA⟩ (${sciPlainText(s.mean_T)}) and ⟨T_DA²⟩ (${sciPlainText(s.mean_T2)})`;
    if (s.ci95) {
      t += `, with 95% percentile intervals from a circular moving-block bootstrap (blocks of ${s.block_ns} ns, ${s.n_boot} resamples, seed ${s.seed}); ` +
        `the integrated autocorrelation time of log₁₀ T_DA, ${num(s.tau_int_ns, 3)} ns, was estimated with Sokal's automatic window (c = ${s.sokal_c})`;
    }
    parts.push(t + ".");
  }
  const g = S.geometry;
  if (g && g.steps && g.steps.frames && !g.steps.error) {
    parts.push(`Per-step decay factors were recomputed from the stored coordinates with the same parameters and agree with the plugin's T_DA to within ` +
      `${g.steps.max_error.toExponential(0)} in log₁₀ for every frame.`);
  }
  return parts.join(" ");
}
function vmdVersion(s) {
  const m = s && /version\s+([\d.]+)/.exec(s);
  return m ? ` ${m[1]}` : "";
}
function sciPlainText(v) {
  if (v == null) return "–";
  const e = Math.floor(Math.log10(v));
  return `${(v / 10 ** e).toFixed(2)} × 10^${e}`;
}

// ------------------------------------------------------------------ tabs, selection, rendering

const PANES = {
  overview: () => { renderCoupling(); renderTopRoutes(); },
  explorer: () => { renderGraph(); if (S.geometry) renderDrivers(); },
  routes: () => renderRoutes(),
  bottlenecks: () => renderBottlenecks(),
  statistics: () => renderStatistics(),
  details: () => renderDetails(),
};

function renderPane() {
  if (!S.state) return;
  PANES[S.tab]();
}

function setTab(name) {
  if (!PANES[name]) name = "overview";
  S.tab = name;
  document.querySelectorAll("#tabs button").forEach((b) => {
    b.classList.toggle("on", b.dataset.tab === name);
    b.setAttribute("aria-selected", b.dataset.tab === name ? "true" : "false");
  });
  document.querySelectorAll(".pane").forEach((p) => p.classList.toggle("on", p.dataset.pane === name));
  // a sandboxed viewer may refuse history changes; the tab still switches
  try { if (location.hash.slice(1) !== name) history.replaceState(null, "", "#" + name); } catch (e) { /* ignore */ }
  hideTip();
  renderPane();
  if (name === "explorer" && S.state) {
    if (!V.started) init3D();
    else if (V.stage) { V.stage.handleResize(); update3D(V.frameShown == null); }
  }
}

function select(frame) {
  S.selected = frame;
  renderStrip(); renderFrameInfo(); renderPane();
  update3D();
  vmdGoto(false);
}
function step(dir) {
  const computed = computedSorted();
  if (!computed.length) return;
  let i = computed.indexOf(S.selected);
  i = i < 0 ? 0 : (i + dir + computed.length) % computed.length;
  select(computed[i]);
}
function togglePlay() {
  S.playing = !S.playing;
  $("play").textContent = S.playing ? "❚❚" : "▶";
  clearInterval(S.playTimer);
  if (S.playing) S.playTimer = setInterval(() => step(1), 700);
}

function renderAll() {
  renderHeader(); renderSummary(); renderStrip(); renderFrameInfo(); renderPane();
}

function wire() {
  $("strip").addEventListener("click", (evt) => { const f = stripFrameAt(evt); if (f != null) select(f); });
  $("strip").addEventListener("mousemove", (evt) => {
    const f = stripFrameAt(evt);
    if (f == null) return;
    const row = framesById().get(f);
    showTip(evt, `frame ${f}${row[1] != null ? ` · ${(row[1] / 1000).toFixed(2)} ns` : ""}<br>` +
      (row[2] ? `log₁₀ T_DA ${num(Math.log10(row[2]))}<br>route ${routeName(row[4])}` : ["", "no path", "error"][row[3]]));
  });
  $("strip").addEventListener("mouseleave", hideTip);
  $("prev").onclick = () => step(-1);
  $("next").onclick = () => step(1);
  $("play").onclick = togglePlay;
  $("strip-colour").onchange = (e) => { S.stripColour = e.target.value; renderStrip(); };
  for (const [id, key] of [["mode", "mode"], ["level", "level"]]) {
    $(id).querySelectorAll("button").forEach((b) => b.addEventListener("click", () => {
      S[key] = b.dataset.v;
      if (key === "level") S.levelChosen = true;
      setSeg(id, b.dataset.v);
      renderGraph();
    }));
  }
  $("weight").onchange = (e) => { S.weight = e.target.value; renderGraph(); };
  $("nodes-level").querySelectorAll("button").forEach((b) => b.addEventListener("click", () => {
    NODES.level = b.dataset.v;
    $("nodes-level").querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === b));
    renderNodes();
  }));
  $("nodes-sort").onchange = (e) => { NODES.sort = e.target.value; renderNodes(); };
  $("pathonly").onchange = (e) => { S.pathOnly = e.target.checked; renderGraph(); };
  $("ghost").onchange = () => update3D();
  $("recenter").onclick = async () => {
    const c = await fetchCoords(S.selected);
    if (c) recentre3D(c, pathSceneIndices(S.selected) || []);
  };
  $("route-search").addEventListener("input", (e) => { S.routeSearch = e.target.value; renderRoutes(); });
  document.querySelectorAll("#tabs button").forEach((b) => b.addEventListener("click", () => setTab(b.dataset.tab)));
  document.addEventListener("keydown", (e) => {
    if (["SELECT", "INPUT", "TEXTAREA"].includes(e.target.tagName)) return;
    if (e.key === "ArrowLeft") { step(-1); e.preventDefault(); }
    if (e.key === "ArrowRight") { step(1); e.preventDefault(); }
    if (e.key === " " && e.target.tagName !== "BUTTON") { togglePlay(); e.preventDefault(); }
  });
  let t = null;
  window.addEventListener("resize", () => { clearTimeout(t); t = setTimeout(renderAll, 120); });
  window.addEventListener("hashchange", () => { const h = location.hash.slice(1); if (PANES[h] && h !== S.tab) setTab(h); });
}

/** First frame to show: once the run is complete, the frame of the most
 * frequent route whose log10 T_DA is closest to the run's geometric mean;
 * while it runs, the first frame computed. */
function typicalFrame() {
  const st = S.state, s = st.stats || {};
  if (st.run.status === "finished" && S.routesRanked.length && s.mean_log10_T != null) {
    const top = S.routesRanked[0].id;
    let best = null;
    const has3d = EMBED && EMBED.coords ? (f) => String(f) in EMBED.coords : () => true;
    for (const r of okFrames()) {
      if (r[4] !== top || !has3d(r[0])) continue;
      if (!best || Math.abs(Math.log10(r[2]) - s.mean_log10_T) < Math.abs(Math.log10(best[2]) - s.mean_log10_T)) best = r;
    }
    if (best) return best[0];
  }
  const done = st.progress.done_in_order || [];
  return done.length ? done[0] : (st.frames[0] ? st.frames[0][0] : null);
}

/** Long paths are unreadable atom by atom: start at residue level. */
function defaultLevel() {
  if (S.levelChosen) return;
  const lens = Object.values(S.state.paths).map((p) => p[0].length).sort((a, b) => a - b);
  S.level = lens.length && quantile(lens, 0.5) > 20 ? "residue" : "atom";
  setSeg("level", S.level);
}

async function poll(first = false) {
  let fresh = null;
  try { fresh = await fetchState(); } catch (e) { /* server gone: keep the last picture */ }
  if (fresh) {
    const hadCoords = S.state && S.state.has_coords;
    S.state = fresh;
    updateDerived();
    defaultLevel();
    if (S.selected == null || !framesById().has(S.selected)) S.selected = typicalFrame();
    if (first) {
      const h = location.hash.slice(1);
      setTab(PANES[h] ? h : "overview");
    }
    renderAll();
    if (S.tab === "explorer" && (!V.started || (!hadCoords && fresh.has_coords))) await init3D();
    else if (V.sceneLoaded) update3D();
    refreshGeometry();
  }
}

(async function main() {
  wire();
  await poll(true);
  await initVMD();
  if (!EMBED) setInterval(() => poll(false), 2000);
})();
