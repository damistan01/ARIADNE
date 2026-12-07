/* ARIADNE monitor: live view of a pathway run.
 *
 * Data comes from the monitor server (/api/...) or, in an exported report,
 * from window.ARIADNE_EMBED. Everything is drawn with plain SVG/canvas; the
 * 3D panel uses NGL.
 */
"use strict";

const EMBED = window.ARIADNE_EMBED || null;
const SVGNS = "http://www.w3.org/2000/svg";
const ROUTE_COLOURS = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e",
  "#17becf", "#8c564b", "#e377c2", "#bcbd22", "#7f7f7f", "#393b79", "#637939"];
const BOND_NAME = { c: "covalent", h: "hbond", t: "through_space", "-": "" };
const DASH = { c: "", h: "6 3", t: "1.5 3.5" };

const S = {
  state: null, etag: null,
  selected: null,          // selected frame
  mode: "frame", level: "atom", weight: "frames",
  window: null,            // [t0_ps, t1_ps] or null
  routeFilter: null,       // route id or null
  highlightEdge: null,     // "a>b" atom ids
  pathOnly: true,          // graph, selected-frame mode: hide what the frame's path does not visit
  playing: false, playTimer: null,
  stripColour: "route",
  scene: null, sceneKeyIndex: null, coordsCache: new Map(),
  geometry: null, geometryVersion: null, comparison: 0, driver: null,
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
function routeColour(id) { return id < 0 ? "#999" : ROUTE_COLOURS[id % ROUTE_COLOURS.length]; }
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
function fmtSci(v) { return v == null ? "–" : v.toExponential(2); }
function frameTime(f) {
  const r = S.state.run;
  return r.t0_ps == null || r.dt_ps == null ? null : r.t0_ps + f * r.dt_ps;
}
const tip = $("tooltip");
function showTip(evt, html) {
  tip.innerHTML = html; tip.style.display = "block";
  const x = Math.min(window.innerWidth - tip.offsetWidth - 8, evt.clientX + 14);
  tip.style.left = x + "px"; tip.style.top = (evt.clientY + 14) + "px";
}
function hideTip() { tip.style.display = "none"; }
function atomLabel(aid) {
  const a = S.state.atoms[aid];
  return `${a[1]}${a[2]}:${a[3]}`;
}
function resLabel(rkey) {
  const r = S.state.residues.find((x) => x.key === rkey);
  return r ? `${r.resname}${r.resid}` : rkey;
}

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
  const m = new Map();
  for (const row of S.state.frames) m.set(row[0], row);
  return m;
}
function okFrames() {
  return S.state.frames.filter((r) => r[3] === 0 && S.state.paths[String(r[0])]);
}
function computedSorted() { return S.state.frames.map((r) => r[0]); }
function filteredFrames() {
  let rows = okFrames();
  if (S.window) rows = rows.filter((r) => r[1] != null && r[1] >= S.window[0] && r[1] <= S.window[1]);
  if (S.routeFilter != null) rows = rows.filter((r) => r[4] === S.routeFilter);
  return rows;
}

/* Aggregate jumps over a set of frames. Returns {edges: Map(key -> {...}),
 * nodes: Map(id -> weight), total, nFrames}. Keys are "a>b>code" for atoms,
 * residue keys "ra>rb>code" for the residue level (code of the crossing step).
 * Per edge, cost statistics over the frames that used it and have per-step
 * costs: cs / cw is the (weighted) mean -log10 eps, i.e. the log of the
 * geometric-mean eps; cmin / cmax the range; nc the number of such frames. At
 * the residue level an edge's cost is that of its crossing step (averaged if a
 * frame crosses the same way twice). */
function aggregate(rows, level, weight) {
  const edges = new Map(), nodes = new Map();
  let total = 0, nFrames = 0;
  for (const row of rows) {
    const p = S.state.paths[String(row[0])];
    if (!p) continue;
    const w = weight === "t2" ? (row[2] || 0) ** 2 : 1;
    total += w; nFrames += 1;
    const [ids, codes] = p;
    const costs = (S.state.step_costs || {})[String(row[0])] || null;
    const seenNodes = new Set(), seenEdges = new Set(), frameCost = new Map();
    for (let k = 0; k < ids.length; k++) {
      const node = level === "atom" ? ids[k] : resKeyOf(ids[k]);
      if (!seenNodes.has(node)) { seenNodes.add(node); nodes.set(node, (nodes.get(node) || 0) + w); }
      if (k === 0) continue;
      let a = level === "atom" ? ids[k - 1] : resKeyOf(ids[k - 1]);
      let b = node;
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
function resKeyOf(aid) { const a = S.state.atoms[aid]; return `${a[4]}:${a[2]}`; }

// ------------------------------------------------------------------ step costs
//
// state.step_costs[f][i] is -log10 eps of the edge ids[i] -> ids[i+1] of frame
// f's best path (pathcore's own edge weight, so the costs add up to
// -log10 T_DA); state.step_dists[f][i] is its length in Å. Frames without
// coordinates, or whose costs did not reproduce T_DA, have no entry.

// Fixed colour domain for -log10 eps, so colours mean the same in every run
// (covalent 0.22; an H-bond at r0h 0.44; through-space 1.2 at 3.5 Å, 1.7 at 4.5 Å).
const COST_DOMAIN = [0, 2];
const COST_STOPS = [[255, 245, 200], [254, 196, 79], [236, 112, 20], [204, 46, 16], [103, 0, 13]];
function costColour(cost) {
  if (cost == null || !isFinite(cost)) return "#9b978f";
  const t = Math.max(0, Math.min(1, (cost - COST_DOMAIN[0]) / (COST_DOMAIN[1] - COST_DOMAIN[0])));
  const x = t * (COST_STOPS.length - 1), i = Math.min(COST_STOPS.length - 2, Math.floor(x)), f = x - i;
  const c = COST_STOPS[i].map((v, k) => Math.round(v + f * (COST_STOPS[i + 1][k] - v)));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}
function hasCosts() { return !!(S.state && S.state.step_costs && Object.keys(S.state.step_costs).length); }

/* Steps of frame f's best path: [{k, a, b, code, cost, dist, eps, share}]
 * with k the index of the edge's second atom (1..n-1), share = cost / total,
 * plus total (= -log10 T_DA) and weakest (index into steps of the largest
 * cost). Costs are null when the frame has no decomposition. */
function frameSteps(frame) {
  const p = S.state.paths[String(frame)];
  if (!p) return null;
  const [ids, codes] = p;
  const costs = (S.state.step_costs || {})[String(frame)] || null;
  const dists = (S.state.step_dists || {})[String(frame)] || null;
  const steps = [];
  let total = 0, weakest = -1;
  for (let k = 1; k < ids.length; k++) {
    const cost = costs ? costs[k - 1] : null;
    steps.push({ k, a: ids[k - 1], b: ids[k], code: codes[k], cost,
      dist: dists ? dists[k - 1] : null, eps: cost == null ? null : 10 ** -cost, share: null });
    if (cost != null) {
      total += cost;
      if (weakest < 0 || cost > steps[weakest].cost) weakest = steps.length - 1;
    }
  }
  if (costs) for (const s of steps) s.share = total > 0 ? s.cost / total : null;
  return { steps, total: costs ? total : null, weakest: costs ? weakest : -1, hasCosts: !!costs };
}

// ------------------------------------------------------------------ header

function renderHeader() {
  const st = S.state, p = st.progress, run = st.run;
  $("runname").textContent = `${run.name}  ·  ${run.donor || ""} → ${run.acceptor || ""}`;
  const status = run.status || p.status || "finished";
  $("status").textContent = status;
  $("status").className = "pill " + status;
  const total = p.n_selected || st.frames.length || 1;
  const counts = { ok: 0, no_path: 0, error: 0 };
  for (const r of st.frames) counts[["ok", "no_path", "error"][r[3]]] += 1;
  $("bar-ok").style.width = (100 * counts.ok / total) + "%";
  $("bar-nopath").style.width = (100 * counts.no_path / total) + "%";
  $("bar-err").style.width = (100 * counts.error / total) + "%";
  const done = counts.ok + counts.no_path + counts.error;
  let text = `${done} / ${total} frames (${(100 * done / total).toFixed(1)}%)`;
  if (counts.no_path) text += ` · ${counts.no_path} no path`;
  if (counts.error) text += ` · ${counts.error} error`;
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
  for (let f = 0; f < n; f++) {
    const row = byId.get(f);
    let colour;
    if (!row) colour = selectedSet.size && !selectedSet.has(f) ? "#f3f2ef" : getComputedStyle(document.documentElement).getPropertyValue("--pending");
    else if (row[3] === 1) colour = "#7d7d7d";
    else if (row[3] === 2) colour = "#c0392b";
    else if (S.stripColour === "coupling") colour = viridis((Math.log10(row[2]) - lo) / ((hi - lo) || 1));
    else colour = routeColour(row[4]);
    if (S.routeFilter != null && row && row[4] !== S.routeFilter) colour = "#d8d5cf";
    ctx.fillStyle = colour;
    ctx.fillRect(f * cw, barTop, Math.max(cw - (cw > 3 ? 0.5 : 0), 0.6), barH);
  }
  if (S.window && st.run.t0_ps != null) {
    const f0 = (S.window[0] - st.run.t0_ps) / st.run.dt_ps, f1 = (S.window[1] - st.run.t0_ps) / st.run.dt_ps;
    ctx.fillStyle = "rgba(180,82,12,0.13)";
    ctx.fillRect(f0 * cw, 2, (f1 - f0 + 1) * cw, H - 4);
  }
  ctx.fillStyle = "#b4520c";
  for (const w of st.progress.workers || []) {
    if (w.current_frame == null || st.run.status !== "running") continue;
    const x = (w.current_frame + 0.5) * cw;
    ctx.beginPath(); ctx.moveTo(x - 5, 1); ctx.lineTo(x + 5, 1); ctx.lineTo(x, 10); ctx.fill();
  }
  if (S.selected != null) {
    const x = (S.selected + 0.5) * cw;
    ctx.fillStyle = "#111";
    ctx.fillRect(x - 1, barTop - 3, 2, barH + 6);
  }
  ctx.fillStyle = "#6b6b70"; ctx.font = "10px system-ui";
  const ticks = 10;
  for (let i = 0; i <= ticks; i++) {
    const f = Math.round(i * (n - 1) / ticks);
    const t = frameTime(f);
    const label = t == null ? `${f}` : `${f} · ${(t / 1000).toFixed(1)} ns`;
    ctx.textAlign = i === 0 ? "left" : i === ticks ? "right" : "center";
    ctx.fillText(label, (f + 0.5) * cw, H - 2);
  }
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

function renderFrameInfo() {
  const box = $("frameinfo");
  if (S.selected == null) { box.textContent = "No frame selected yet."; return; }
  const row = framesById().get(S.selected);
  if (!row) { box.textContent = ""; return; }
  const status = ["ok", "no path", "error"][row[3]];
  const t = row[1] != null ? `${(row[1] / 1000).toFixed(2)} ns` : "";
  const route = S.state.routes.find((r) => r.id === row[4]);
  let html = `<b>Frame ${row[0]}</b> · ${t} · ${status}`;
  if (row[2]) html += ` · T_DA ${fmtSci(row[2])} (log₁₀ ${Math.log10(row[2]).toFixed(2)})`;
  if (route) html += ` · <span class="sw" style="background:${routeColour(route.id)}"></span> ${route.label}`;
  const p = S.state.paths[String(row[0])];
  if (p) {
    const c = S.state.run.colors;
    const col = { c: c.covalent, h: c.hbond, t: c.through_space };
    const parts = p[0].map((aid, k) => {
      const lab = atomLabel(aid);
      if (k === 0) return lab;
      return `<span class="bt" style="background:${col[p[1][k]]}55">${BOND_NAME[p[1][k]].replace("_", "-")}</span>${lab}`;
    });
    html += `<div class="steps">${parts.join(" ")}</div>`;
  }
  box.innerHTML = html;
}

// ------------------------------------------------------------------ graph layout

const ATOM_DX = 28;      // atom column spacing, room for 9.5 px atom names
const ATOM_FONT = 9.5;

function layout() {
  const st = S.state;
  const W = Math.max(600, $("graph").parentNode.clientWidth || 800);
  const atomsByRes = new Map();
  st.atoms.forEach((a, id) => {
    const k = `${a[4]}:${a[2]}`;
    if (!atomsByRes.has(k)) atomsByRes.set(k, []);
    atomsByRes.get(k).push(id);
  });
  for (const ids of atomsByRes.values()) ids.sort((x, y) => (st.atom_x[x] || 0) - (st.atom_x[y] || 0));
  const lanes = [...new Set(st.residues.map((r) => r.lane))];
  const maxLane = Math.max(1, ...lanes.map(Math.abs));
  const laneH = 100;
  const H = (2 * maxLane + 1) * laneH + 20;
  const boxes = new Map();
  const perLane = new Map();
  for (const r of st.residues) {
    const n = (atomsByRes.get(r.key) || []).length;
    const cols = n > 9 ? Math.ceil(n / 2) : n;
    const w = S.level === "atom" ? Math.max(58, cols * ATOM_DX + 12) : 78;
    const h = S.level === "atom" ? (n > 9 ? 66 : 46) : 38;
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
      atomPos.set(id, { x: b.x + 6 + ATOM_DX / 2 + col * ATOM_DX, y: b.y + 27 + row * 22 });
    });
  }
  return { W: maxRight, H, boxes, atomPos, atomsByRes };
}

function nodePoint(L, node) {
  if (S.level === "atom") return L.atomPos.get(node);
  const b = L.boxes.get(node);
  return { x: b.x + b.w / 2, y: b.y + b.h / 2 };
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
  // edges between atoms on one row bend more, so they do not run over the atoms between
  // (upwards, away from the atom names; parallel edges keep their own side)
  if (S.level === "atom" && Math.abs(dy) < 4) {
    const up = dx > 0 ? -1 : 1;
    bend = (bend < 0 ? -up : up) * (Math.abs(bend) < 1 ? 1.6 : Math.abs(bend) + 1.2);
  }
  const off = bend * Math.min(40, len / 5);
  return { p, q, c: { x: mx - dy / len * off, y: my + dx / len * off } };
}

function edgePath(L, e, bend) {
  const g = edgeGeom(L, e, bend);
  return g && `M${g.p.x},${g.p.y} Q${g.c.x},${g.c.y} ${g.q.x},${g.q.y}`;
}

/* Midpoint of the curve, and the unit normal pointing to its outer (bulging) side. */
function edgeMid(g) {
  const m = { x: (g.p.x + 2 * g.c.x + g.q.x) / 4, y: (g.p.y + 2 * g.c.y + g.q.y) / 4 };
  let nx = g.c.x - m.x, ny = g.c.y - m.y, n = Math.hypot(nx, ny);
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

// Stroke width of a path step: grows with its cost, so weak links are fat.
function costWidth(cost) { return cost == null ? 3.2 : 2 + 2.4 * Math.min(3, Math.max(0, cost)); }
// Bond-type dash pattern scaled with the stroke width (round caps for dots).
function dashFor(code, w) {
  if (code === "h") return `${(1.6 * w).toFixed(1)} ${(2.2 * w).toFixed(1)}`;
  if (code === "t") return `0.01 ${(1.9 * w).toFixed(1)}`;
  return "";
}
function fmtEps(eps) { return eps == null ? "–" : (eps >= 1e-3 ? eps.toPrecision(3) : eps.toExponential(2)); }
function fmtNeg(v) { return (v < 0 ? "−" : "") + Math.abs(v).toFixed(2); }

function arrowMarker(defs, id, fill, size) {
  const m = el("marker", { id, viewBox: "0 0 10 10", refX: 5, refY: 5, markerUnits: "userSpaceOnUse",
    markerWidth: size, markerHeight: size, orient: "auto" }, defs);
  el("path", { d: "M1,1.2 L9,5 L1,8.8 Z", fill, stroke: "#1d1d1f", "stroke-width": 1.1, "stroke-linejoin": "round" }, m);
  return `url(#${id})`;
}

function graphText(parent, x, y, text, attrs = {}) {
  const t = el("text", { x, y, "text-anchor": "middle", "dominant-baseline": "central", ...attrs }, parent);
  t.textContent = text;
  return t;
}

/* Rounded label with a leader line to (ax, ay); kept inside the drawing. */
function graphBadge(parent, L, ax, ay, x, y, text) {
  const g = el("g", { class: "badge" }, parent);
  const line = el("line", { x1: ax, y1: ay, stroke: "#67000d", "stroke-width": 1.2 }, g);
  const rect = el("rect", { rx: 4, fill: "#67000d" }, g);
  const t = graphText(g, 0, 0, text, { "font-size": 10.5, "font-weight": 600, fill: "#fff" });
  const w = t.getComputedTextLength() + 12, h = 17;
  x = Math.max(w / 2 + 2, Math.min(L.W - w / 2 - 2, x));
  y = Math.max(h / 2 + 2, Math.min(L.H - h / 2 - 2, y));
  t.setAttribute("x", x); t.setAttribute("y", y + 0.5);
  rect.setAttribute("x", x - w / 2); rect.setAttribute("y", y - h / 2);
  rect.setAttribute("width", w); rect.setAttribute("height", h);
  line.setAttribute("x2", x); line.setAttribute("y2", y);
  return g;
}

function setHighlight(key) {
  S.highlightEdge = S.highlightEdge === key ? null : key;
  renderGraph(); renderLadder(); update3D();
}

/* The selected frame's path at the current level. Atom level: every step.
 * Residue level: the steps whose endpoints are in different residues (an
 * inter-residue edge costs its crossing step), plus per residue the steps
 * inside it. Each step carries `run`, log10 T_DA after it. */
function framePathAtLevel(frame) {
  const fs = frameSteps(frame);
  if (!fs) return null;
  let run = 0;
  for (const s of fs.steps) { if (s.cost != null) run -= s.cost; s.run = fs.hasCosts ? run : null; }
  const weakK = fs.weakest >= 0 ? fs.steps[fs.weakest].k : -1;
  const edges = [], intra = new Map(), nodes = new Set();
  for (const s of fs.steps) {
    const na = S.level === "atom" ? s.a : resKeyOf(s.a), nb = S.level === "atom" ? s.b : resKeyOf(s.b);
    nodes.add(na); nodes.add(nb);
    if (na === nb && S.level === "residue") {
      let r = intra.get(na);
      if (!r) { r = { n: 0, cost: 0, codes: { c: 0, h: 0, t: 0 }, steps: [] }; intra.set(na, r); }
      r.n += 1; r.codes[s.code] = (r.codes[s.code] || 0) + 1; r.steps.push(s);
      if (s.cost != null) r.cost += s.cost;
      continue;
    }
    edges.push({ ...s, na, nb, weakest: s.k === weakK });
  }
  return { fs, edges, intra, nodes, weakK, n: fs.steps.length };
}

function stepTip(s, fp) {
  const head = `<b>${atomLabel(s.a)} → ${atomLabel(s.b)}</b> · ${BOND_NAME[s.code].replace("_", "-")}` +
    ` · step ${s.k} of ${fp.n}` +
    (S.level === "residue" ? `<br>crossing step ${resLabel(resKeyOf(s.a))} → ${resLabel(resKeyOf(s.b))}` : "");
  if (s.cost == null) {
    return head + `<br><i>no per-step cost for this frame (no coordinates)</i><br><i>click to highlight in 3D</i>`;
  }
  return head +
    `<br>distance ${s.dist == null ? "–" : s.dist.toFixed(2) + " Å"}` +
    `<br>ε = ${fmtEps(s.eps)} · cost −log₁₀ ε = ${s.cost.toFixed(3)}` +
    `<br>${(100 * s.share).toFixed(1)}% of −log₁₀ T_DA (${fp.fs.total.toFixed(2)})` +
    `<br>running log₁₀ T_DA after this step: ${fmtNeg(s.run)}` +
    (s.weakest ? `<br><b>bottleneck</b>: the largest single-step cost on this path` : "") +
    `<br><i>click to highlight in 3D</i>`;
}

function renderGraph() {
  const svg = $("graph");
  svg.innerHTML = "";
  const st = S.state;
  const super_ = S.mode === "super";
  $("pathonly").disabled = super_;
  if (!st.residues.length) {
    el("text", { x: 20, y: 40, fill: "#6b6b70" }, svg).textContent = "No pathway computed yet.";
    renderGraphLegend(false, false, false);
    return;
  }
  const L = layout();
  svg.setAttribute("viewBox", `0 0 ${L.W} ${L.H}`);
  // A drawing that would shrink below ~90 % is shown at full size in a
  // scrolling box instead, so that labels stay readable.
  const wrap = svg.parentNode, avail = wrap.clientWidth || L.W;
  const fits = L.W <= avail * 1.1 && avail * L.H / L.W <= 620 / 0.9;
  wrap.classList.toggle("scroll", !fits);
  if (fits) {
    svg.style.width = "";
    svg.style.height = Math.min(620, Math.max(200, avail * L.H / L.W)) + "px";
  } else {
    svg.style.width = L.W + "px";
    svg.style.height = L.H + "px";
  }
  const defs = el("defs", {}, svg);
  const rows = filteredFrames();
  const agg = aggregate(rows, S.level, S.weight);
  const ink = "#1d1d1f";

  const frameRow = S.selected != null ? framesById().get(S.selected) : null;
  const fp = !super_ && frameRow && st.paths[String(frameRow[0])] ? framePathAtLevel(frameRow[0]) : null;
  const costed = !!(fp && fp.fs.hasCosts);
  const pathOnly = !!(fp && S.pathOnly);
  const pathRes = new Set(fp ? fp.fs.steps.flatMap((s) => [resKeyOf(s.a), resKeyOf(s.b)]) : []);
  const pathAtoms = new Set(fp ? fp.fs.steps.flatMap((s) => [s.a, s.b]) : []);
  const usedRes = new Set([...agg.nodes.keys()].map((n) => (S.level === "atom" ? resKeyOf(n) : n)));

  // residue boxes (positions never depend on the toggle, so frames do not reflow);
  // their names go on a layer above the edges
  const boxLayer = el("g", {}, svg), edgeLayer = el("g", {}, svg), boxText = el("g", { class: "boxtext" }, svg);
  for (const b of L.boxes.values()) {
    const onPath = pathRes.has(b.key);
    if (pathOnly && !onPath) continue;
    const g = el("g", { class: "resbox" }, boxLayer);
    const tg = el("g", {}, boxText);
    if (!usedRes.has(b.key) && !onPath) { g.setAttribute("opacity", 0.35); tg.setAttribute("opacity", 0.35); }
    const visits = S.level === "residue" ? (agg.nodes.get(b.key) || 0) / (agg.total || 1) : 0;
    el("rect", {
      x: b.x, y: b.y, width: b.w, height: b.h, rx: 7,
      fill: S.level === "residue" && !fp ? `rgba(29,29,31,${0.04 + 0.3 * visits})` : (onPath && fp ? "#f4f1ea" : "#faf9f6"),
      stroke: onPath && fp ? "#a9a59c" : "#cfccc5",
    }, g);
    const label = el("text", { x: b.x + 7, y: b.y + 13, "font-size": 11, "font-weight": 600, fill: "#333" }, tg);
    label.textContent = `${b.r.resname}${b.r.resid}`;
    const inside = fp && costed && S.level === "residue" ? fp.intra.get(b.key) : null;
    if (inside) {
      const t = el("text", { x: b.x + 7, y: b.y + b.h - 6, "font-size": 10, fill: "#555" }, tg);
      t.textContent = `inside ${inside.cost.toFixed(2)}`;
    }
    g.addEventListener("mousemove", (evt) => {
      const n = agg.nodes.get(b.key);
      let html = `<b>${b.r.resname}${b.r.resid}</b> (segid ${b.r.segid})`;
      if (S.level === "residue" && n) html += `<br>on the path in ${(100 * n / agg.total).toFixed(1)}% of shown frames`;
      const r = fp && S.level === "residue" ? fp.intra.get(b.key) : null;
      if (fp && S.level === "residue" && onPath) {
        if (!r) html += `<br>frame ${S.selected}: no step inside this residue`;
        else {
          const kinds = Object.entries(r.codes).filter(([, v]) => v).map(([c, v]) => `${v} ${BOND_NAME[c].replace("_", "-")}`).join(", ");
          html += `<br>frame ${S.selected}: ${r.n} step(s) inside this residue (${kinds})`;
          if (costed) {
            html += `<br>Σ −log₁₀ ε inside = ${r.cost.toFixed(3)} (ε product ${fmtEps(10 ** -r.cost)})` +
              `<br>${(100 * r.cost / fp.fs.total).toFixed(1)}% of −log₁₀ T_DA (${fp.fs.total.toFixed(2)})`;
          }
        }
      }
      showTip(evt, html);
    });
    g.addEventListener("mouseleave", hideTip);
  }

  const maxW = Math.max(...[...agg.edges.values()].map((e) => e.w), 1e-300);

  // bend parallel edges between the same pair
  const pairCount = new Map();
  const edges = [...agg.edges.values()].sort((x, y) => x.w - y.w);
  for (const e of edges) {
    const pk = [e.a, e.b].sort().join("|");
    const k = pairCount.get(pk) || 0;
    pairCount.set(pk, k + 1);
    e.bend = k === 0 ? 0.35 : (k % 2 ? -1 : 1) * (0.35 + 0.5 * Math.ceil(k / 2));
  }
  const superCosts = super_ && hasCosts();
  if (!pathOnly) {
    for (const e of edges) {
      const d = edgePath(L, e, e.bend);
      if (!d) continue;
      const frac = e.w / (agg.total || 1);
      const rel = e.w / maxW;
      const mean = e.cw > 0 ? e.cs / e.cw : null;
      const key = `${e.a}>${e.b}`;
      if (super_) {
        const width = 1 + 6.5 * rel;
        const opacity = superCosts ? 0.2 + 0.8 * Math.sqrt(rel) : 0.1 + 0.9 * Math.sqrt(rel);
        if (S.highlightEdge === key) {
          el("path", { d, fill: "none", stroke: "#ff2d55", "stroke-width": width + 6, "stroke-linecap": "round" }, edgeLayer);
        }
        if (superCosts) {
          el("path", { d, fill: "none", stroke: ink, "stroke-opacity": opacity * 0.75, "stroke-width": width + 1.6,
            "stroke-dasharray": DASH[e.code] || "", "stroke-linecap": "round" }, edgeLayer);
        }
        el("path", {
          d, fill: "none", stroke: superCosts ? costColour(mean) : ink,
          "stroke-opacity": superCosts ? Math.min(1, opacity + 0.2) : opacity, "stroke-width": width,
          "stroke-dasharray": DASH[e.code] || "", "stroke-linecap": "round",
        }, edgeLayer);
      } else {
        el("path", {
          d, fill: "none", stroke: S.highlightEdge === key ? "#ff2d55" : "#9b978f",
          "stroke-opacity": S.highlightEdge === key ? 1 : 0.14, "stroke-width": S.highlightEdge === key ? 2.5 : 1.2,
          "stroke-dasharray": DASH[e.code] || "", "stroke-linecap": "round",
        }, edgeLayer);
      }
      const hit = el("path", { d, fill: "none", stroke: "transparent", "stroke-width": 10, class: super_ ? "hit-path" : "hit-bg" }, edgeLayer);
      hit.style.cursor = "pointer";
      hit.addEventListener("mousemove", (evt) => {
        const meanLog = e.logs.length ? (e.logs.reduce((a, b) => a + b, 0) / e.logs.length).toFixed(2) : "–";
        const a = S.level === "atom" ? atomLabel(e.a) : resLabel(e.a);
        const b = S.level === "atom" ? atomLabel(e.b) : resLabel(e.b);
        let html = `<b>${a} → ${b}</b> · ${BOND_NAME[e.code].replace("_", "-")}` +
          (S.level === "residue" ? " (crossing step)" : "") +
          `<br>used in ${e.n} of ${agg.nFrames} shown frame(s) (${(100 * e.n / (agg.nFrames || 1)).toFixed(1)}%)` +
          (S.weight === "t2" ? `, ${(100 * frac).toFixed(1)}% of ΣT_DA²` : "");
        if (e.nc) {
          html += `<br>${S.weight === "t2" ? "T_DA²-weighted mean" : "mean"} cost when used: −log₁₀ ε = ${mean == null ? "–" : mean.toFixed(3)}` +
            (mean == null ? "" : ` (ε ${fmtEps(10 ** -mean)}, geometric mean)`) +
            `<br>range ${e.cmin.toFixed(3)}–${e.cmax.toFixed(3)} over ${e.nc} frame(s)` +
            (e.nc < e.n ? ` (no cost data for ${e.n - e.nc})` : "") +
            `<br><i>conditional on being used: frames that avoid this jump do not count</i>`;
        } else if (hasCosts()) html += `<br>no per-step cost data for these frames`;
        html += `<br>mean log₁₀ T_DA of those frames: ${meanLog}<br><i>click to highlight in 3D</i>`;
        showTip(evt, html);
      });
      hit.addEventListener("mouseleave", hideTip);
      hit.addEventListener("click", () => setHighlight(key));
    }
  }

  // selected frame on top: colour and width by cost, arrows donor → acceptor
  const labelLayer = el("g", {}, svg);
  const badges = [];
  if (fp) {
    const c = st.run.colors, vmd = { c: c.covalent, h: c.hbond, t: c.through_space };
    fp.edges.forEach((s, i) => {
      const ag = agg.edges.get(`${s.na}>${s.nb}>${s.code}`);
      const g = edgeGeom(L, { a: s.na, b: s.nb }, ag ? ag.bend : 0.35);
      if (!g) return;
      const w = costed ? costWidth(s.cost) : 3.2;
      const colour = costed ? costColour(s.cost) : vmd[s.code];
      const dash = costed ? dashFor(s.code, w) : (DASH[s.code] || "");
      const cap = s.code === "h" ? "butt" : "round";
      const d = splitEdgePath(g);
      const key = `${s.a}>${s.b}`;
      if (S.highlightEdge === key) {
        el("path", { d, fill: "none", stroke: "#ff2d55", "stroke-width": w + 7, "stroke-linecap": "round" }, edgeLayer);
      }
      el("path", { d, fill: "none", stroke: ink, "stroke-width": w + 2.2, "stroke-linecap": cap,
        "stroke-dasharray": dash }, edgeLayer);
      const mid = edgeMid(g);
      const top = el("path", { d, fill: "none", stroke: colour, "stroke-width": w, "stroke-linecap": cap,
        "stroke-dasharray": dash }, edgeLayer);
      if (mid.len > 40) top.setAttribute("marker-mid", arrowMarker(defs, `arw${i}`, colour, 7 + 0.9 * w));
      const hit = el("path", { d, fill: "none", stroke: "transparent", "stroke-width": Math.max(10, w + 4), class: "hit-path" }, labelLayer);
      hit.style.cursor = "pointer";
      hit.addEventListener("mousemove", (evt) => showTip(evt, stepTip(s, fp)));
      hit.addEventListener("mouseleave", hideTip);
      hit.addEventListener("click", () => setHighlight(key));
      if (!costed) return;
      const off = w / 2 + 9;
      if (s.weakest) {
        badges.push({ ax: mid.m.x + mid.n.x * w / 2, ay: mid.m.y + mid.n.y * w / 2,
          x: mid.m.x + mid.n.x * (off + 14), y: mid.m.y + mid.n.y * (off + 14), s });
      } else if (s.code !== "c" || S.level === "residue") {
        graphText(labelLayer, mid.m.x + mid.n.x * off, mid.m.y + mid.n.y * off, s.cost.toFixed(2),
          { class: "costlabel", "font-size": 10, "font-weight": 600, fill: "#3a3733" });
      }
    });
    // residue level: a bottleneck inside a residue is marked on its box
    if (costed && S.level === "residue" && fp.weakK > 0 && !fp.edges.some((s) => s.weakest)) {
      const s = fp.fs.steps[fp.fs.weakest], b = L.boxes.get(resKeyOf(s.a));
      if (b) badges.push({ ax: b.x + b.w / 2, ay: b.y, x: b.x + b.w / 2, y: b.y - 16, s, inside: true });
    }
  }

  // atoms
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
      const t = el("text", { x: p.x, y: p.y + 15, "font-size": ATOM_FONT, "text-anchor": "middle",
        fill: on && fp ? "#1d1d1f" : "#555", class: "atomname" }, g);
      t.textContent = st.atoms[id][3];
      g.addEventListener("mousemove", (evt) => {
        let html = `<b>${atomLabel(id)}</b><br>on the path in ${(100 * frac).toFixed(1)}% of shown frames`;
        if (fp && on) {
          const k = fp.fs.steps.findIndex((s) => s.b === id);
          const role = k < 0 ? "donor" : (k === fp.fs.steps.length - 1 ? "acceptor" : `atom ${k + 1} of ${fp.n + 1}`);
          html += `<br>frame ${S.selected}: ${role} on its best path`;
          if (k >= 0 && fp.fs.steps[k].run != null) {
            html += `<br>log₁₀ of the ε product from the donor to here: ${fmtNeg(fp.fs.steps[k].run)}`;
          }
        }
        showTip(evt, html);
      });
      g.addEventListener("mouseleave", hideTip);
    }
  }
  for (const bd of badges) {
    const s = bd.s;
    const g = graphBadge(svg, L, bd.ax, bd.ay, bd.x, bd.y,
      `bottleneck${bd.inside ? " (inside)" : ""}: ${s.cost.toFixed(2)} · ${(100 * s.share).toFixed(0)}%`);
    g.addEventListener("mousemove", (evt) => showTip(evt, stepTip({ ...s, weakest: true }, fp)));
    g.addEventListener("mouseleave", hideTip);
  }

  // filter text and legend
  const bits = [];
  if (S.window) bits.push(`time ${(S.window[0] / 1000).toFixed(1)}–${(S.window[1] / 1000).toFixed(1)} ns`);
  if (S.routeFilter != null) bits.push(`route: ${S.state.routes.find((r) => r.id === S.routeFilter)?.label}`);
  let info;
  if (super_) info = `Superimposed over ${rows.length} frame(s)`;
  else if (!fp) info = `Frame ${S.selected ?? "–"}: no path · all ${rows.length} shown frame(s) in grey`;
  else {
    info = `Frame ${S.selected}: ${fp.n} steps` +
      (costed ? `, Σ −log₁₀ ε = ${fp.fs.total.toFixed(2)} = −log₁₀ T_DA` : ", no per-step costs (no coordinates)") +
      (pathOnly ? " · only this path shown" : ` · on top of all ${rows.length} shown frame(s) in grey`);
  }
  $("filterinfo").textContent = info + (bits.length && (super_ || !pathOnly) ? " · restricted to " + bits.join(", ") : "") +
    (fits ? "" : " · large graph: scroll to see all of it");
  // bring the selected frame's path into view once per selection, if it is off screen
  if (!fits && fp && S.graphScrolledFor !== `${S.selected}|${S.level}`) {
    S.graphScrolledFor = `${S.selected}|${S.level}`;
    const pts = [...fp.nodes].map((n) => nodePoint(L, n)).filter(Boolean);
    const x0 = Math.min(...pts.map((q) => q.x)), x1 = Math.max(...pts.map((q) => q.x));
    const y0 = Math.min(...pts.map((q) => q.y)), y1 = Math.max(...pts.map((q) => q.y));
    const seen = x0 >= wrap.scrollLeft && x1 <= wrap.scrollLeft + wrap.clientWidth &&
      y0 >= wrap.scrollTop && y1 <= wrap.scrollTop + wrap.clientHeight;
    if (!seen) {
      wrap.scrollLeft = Math.max(0, (x0 + x1) / 2 - wrap.clientWidth / 2);
      wrap.scrollTop = Math.max(0, (y0 + y1) / 2 - wrap.clientHeight / 2);
    }
  }
  renderGraphLegend(super_, costed, superCosts);
}

/* Cost of a covalent step as the run computed it (it depends only on the
 * run's parameters), or null if no frame has per-step costs. */
function covalentCost() {
  for (const [f, costs] of Object.entries(S.state.step_costs || {})) {
    const p = S.state.paths[f];
    if (!p) continue;
    const k = p[1].indexOf("c", 1);
    if (k > 0) return costs[k - 1];
  }
  return null;
}

function renderGraphLegend(super_, costed, superCosts) {
  const legend = $("graph-legend");
  legend.innerHTML = "";
  const cov = covalentCost();
  const add = (html, cls) => {
    const span = document.createElement("span");
    if (cls) span.className = cls;
    span.innerHTML = html;
    legend.appendChild(span);
    return span;
  };
  if (costed || superCosts) {
    // colour bar over the fixed domain -log10 eps 0..2, with eps underneath
    const w = 200, x0 = 8, x1 = w - 14;
    const stops = [0, 0.25, 0.5, 0.75, 1].map((t) =>
      `<stop offset="${t}" stop-color="${costColour(COST_DOMAIN[0] + t * (COST_DOMAIN[1] - COST_DOMAIN[0]))}"/>`).join("");
    const ticks = [0, 0.5, 1, 1.5, 2].map((v) => {
      const x = x0 + (x1 - x0) * v / COST_DOMAIN[1];
      const eps = { 0: "1", 0.5: "0.32", 1: "0.1", 1.5: "0.032", 2: "≤0.01" }[v];
      return `<line x1="${x}" y1="13" x2="${x}" y2="25" stroke="#6b6b70"/>` +
        `<text x="${x}" y="10" text-anchor="middle">${v === 2 ? "≥2" : v}</text>` +
        `<text x="${x}" y="36" text-anchor="middle">${eps}</text>`;
    }).join("");
    const covX = cov == null ? null : x0 + (x1 - x0) * Math.min(cov, COST_DOMAIN[1]) / COST_DOMAIN[1];
    add(`<span class="cbtitle">${super_ ? "mean step cost when used" : "step cost"}<br>−log₁₀ ε<br><span class="cbsub">ε</span></span>` +
      `<svg class="costbar" width="${w}" height="40"><defs><linearGradient id="graph-costgrad">${stops}</linearGradient></defs>` +
      `<rect x="${x0}" y="14" width="${x1 - x0}" height="10" fill="url(#graph-costgrad)" stroke="#cfccc5"/>` +
      (covX == null ? "" : `<path d="M${covX},14 l-3,-4 h6 z" fill="#1d1d1f"><title>covalent step</title></path>`) + `${ticks}</svg>`, "costbar-wrap");
  }
  const dashes = [["c", "covalent"], ["h", "H-bond"], ["t", "through-space"]].map(([code, name]) =>
    `<span><svg width="34" height="10"><line x1="3" y1="5" x2="31" y2="5" stroke="#1d1d1f" stroke-width="2.5" stroke-linecap="round" stroke-dasharray="${DASH[code]}"/></svg> ${name}</span>`).join("");
  add(dashes, "dashes");
  if (super_) {
    add(superCosts
      ? "Width = how often the jump is used. Colour = its mean −log₁₀ ε over the frames that use it (= geometric-mean ε; weighted by T_DA² when weight is T_DA²); grey = no cost data."
      : "Darker and thicker = jump used in more frames.", "legend-note");
  } else if (costed) {
    add("Colour and width = step cost −log₁₀ ε (thick and dark = weak link); arrows point donor → acceptor. " +
      `Numbers are step costs${cov == null ? "" : ` (covalent steps ${cov.toFixed(2)}, ▾ on the bar, are not labelled)`}. ` +
      "<b>Bottleneck</b> = the largest single-step cost; % = its share of −log₁₀ T_DA." +
      (S.level === "residue" ? " “inside” = Σ cost of the steps within a residue." : "") +
      (S.pathOnly ? "" : " Grey = every jump in the shown frames."), "legend-note");
  } else {
    add("Coloured = the selected frame's path (VMD colours), arrows donor → acceptor" +
      (S.pathOnly ? "" : "; grey = every jump in the shown frames") +
      (hasCosts() ? "" : ". No per-step costs in this run (no coordinates)."), "legend-note");
  }
}

// ------------------------------------------------------------------ decay ladder

// A waterfall of the selected frame's best path. x runs along the path (donor
// left, acceptor right); y is the running log10 of the product of the step
// couplings, Σ log10 eps, which starts at 0 at the donor and ends at
// log10 T_DA at the acceptor. Each bar is one step and drops by its cost
// -log10 eps. Runs of consecutive covalent steps inside one residue are drawn
// as one stacked bar so the eye goes to the non-covalent jumps.

const LADDER_BOND = { c: "covalent", h: "H-bond", t: "through-space" };
const LADDER_SHORT = { c: "cov", h: "H-bond", t: "space" };

/* Segments of a frameSteps() result: [{steps, code, merged, before, after,
 * cost}] with before/after the running Σ cost (= -running log10) around the
 * segment. Each step also gets before/after. */
function ladderSegments(fs) {
  const segs = [];
  for (const s of fs.steps) {
    const intra = s.code === "c" && resKeyOf(s.a) === resKeyOf(s.b);
    const last = segs[segs.length - 1];
    if (intra && last && last.intra && resKeyOf(last.steps[0].a) === resKeyOf(s.a)) last.steps.push(s);
    else segs.push({ steps: [s], intra, code: s.code });
  }
  let run = 0;
  for (const g of segs) {
    g.before = run;
    for (const s of g.steps) { s.before = run; run += s.cost; s.after = run; }
    g.after = run;
    g.cost = g.after - g.before;
    g.merged = g.steps.length > 1;
  }
  return segs;
}

/* "HM1 925" rather than resLabel's "HM1925" when the residue name ends in a digit. */
function ladderResLabel(rkey) {
  const r = S.state.residues.find((x) => x.key === rkey);
  if (!r) return rkey;
  return /\d$/.test(r.resname) ? `${r.resname} ${r.resid}` : `${r.resname}${r.resid}`;
}
function fmtEps(e) { return e >= 1e-3 ? e.toPrecision(3) : e.toExponential(2); }
function fmtLog(v) { return (v <= -0.0005 ? "−" + (-v).toFixed(3) : (0).toFixed(3)); }

function ladderStepTip(s, fs, header) {
  const dist = s.dist != null ? `${s.dist.toFixed(2)} Å` : "–";
  return (header ? header + "<br>" : "") +
    `<b>${atomLabel(s.a)} → ${atomLabel(s.b)}</b> · ${LADDER_BOND[s.code]}<br>` +
    `distance ${dist} · ε = ${fmtEps(s.eps)}<br>` +
    `cost −log₁₀ ε = ${s.cost.toFixed(3)} (${(100 * s.share).toFixed(1)}% of −log₁₀ T_DA = ${fs.total.toFixed(3)})<br>` +
    `running log₁₀ ∏ε after this step: ${fmtLog(-s.after)}<br><i>click to highlight in graph and 3D</i>`;
}

function ladderMessage(svg, text) {
  svg.style.display = "none";
  const box = $("ladder-summary");
  box.innerHTML = "";
  const div = document.createElement("div");
  div.className = "ladder-msg";
  div.textContent = text;
  box.appendChild(div);
}

function renderLadder() {
  const svg = $("ladder"), summary = $("ladder-summary"), legend = $("ladder-legend");
  svg.innerHTML = ""; summary.innerHTML = ""; legend.innerHTML = "";
  delete svg.dataset.end; delete svg.dataset.logt;
  svg.style.display = "";
  const st = S.state;
  if (S.selected == null) { ladderMessage(svg, "No frame selected yet."); return; }
  const row = framesById().get(S.selected);
  if (!row || row[3] !== 0 || !st.paths[String(S.selected)]) {
    ladderMessage(svg, `Frame ${S.selected} has no pathway (${row ? ["ok", "no path", "error"][row[3]] : "not computed"}), so there is nothing to decompose.`);
    return;
  }
  if (!hasCosts()) {
    ladderMessage(svg, "No per-step couplings for this run: they are computed from the atom coordinates, and this run has none. " +
      `Only this frame's total is known: log₁₀ T_DA = ${fmtLog(Math.log10(row[2]))}.`);
    return;
  }
  const fs = frameSteps(S.selected);
  if (!fs || !fs.hasCosts) {
    ladderMessage(svg, `No per-step couplings for frame ${S.selected} (no coordinates for it, or its step costs did not reproduce T_DA). ` +
      `Its total: log₁₀ T_DA = ${fmtLog(Math.log10(row[2]))}.`);
    return;
  }
  const segs = ladderSegments(fs);
  const logT = Math.log10(row[2]);
  const end = -fs.total;
  svg.dataset.end = end; svg.dataset.logt = logT;

  // --- geometry
  const W = Math.max(600, svg.clientWidth || 1000);
  const n = segs.length;
  const m = { l: 56, r: 128, t: 26, b: 0 };
  const slot = (W - m.l - m.r) / n;
  const barW = Math.max(4, Math.min(46, slot * 0.62));
  const X = (i) => m.l + i * slot;              // node i: boundary before segment i

  // residue groups over nodes (node 0 = donor atom, node j+1 = end of segment j)
  const nodeAtoms = [segs[0].steps[0].a, ...segs.map((g) => g.steps[g.steps.length - 1].b)];
  const groups = [];
  nodeAtoms.forEach((aid, i) => {
    const rk = resKeyOf(aid), last = groups[groups.length - 1];
    if (last && last.rk === rk) last.i1 = i; else groups.push({ rk, i0: i, i1: i });
  });
  const charW = 6.1, rowsEnd = [];
  for (const g of groups) {
    g.label = ladderResLabel(g.rk);
    g.cx = (X(g.i0) + X(g.i1)) / 2;
    const half = g.label.length * charW / 2;
    g.cx = Math.max(m.l - 20 + half, Math.min(W - 4 - half, g.cx));
    let r = 0;
    while (rowsEnd[r] != null && rowsEnd[r] > g.cx - half - 6) r++;
    rowsEnd[r] = g.cx + half;
    g.row = r;
  }
  const plotH = 220, labelBand = 40;            // bar labels below the bars
  m.b = labelBand + 14 + 14 * rowsEnd.length + 18;
  const H = m.t + plotH + m.b;
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  svg.style.height = H + "px";

  const lo = Math.min(end, logT);
  const span = Math.ceil(-lo + 1e-9);
  const yMin = -Math.max(1, span);
  const Y = (v) => m.t + (0 - v) / (0 - yMin) * plotH;
  const yBase = m.t + plotH;

  // --- axes
  const ax = el("g", { class: "axis" }, svg);
  const tickStep = span > 20 ? 4 : span > 8 ? 2 : span > 3 ? 1 : 0.5;
  for (let v = 0; v >= yMin - 1e-9; v -= tickStep) {
    el("line", { x1: m.l, x2: W - m.r + 6, y1: Y(v), y2: Y(v), "stroke-opacity": v === 0 ? 0.9 : 0.45 }, ax);
    el("text", { x: m.l - 6, y: Y(v) + 3.5, "text-anchor": "end" }, ax).textContent = v === 0 ? "0" : "−" + (-v);
  }
  const yMid = m.t + plotH / 2;
  el("text", { x: 12, y: yMid, transform: `rotate(-90 12 ${yMid})`, "text-anchor": "middle" }, ax)
    .textContent = "running log₁₀ ∏ε";

  // --- residue brackets along the bottom
  const resTop = yBase + labelBand + 8;
  const rg = el("g", { class: "axis" }, svg);
  for (const g of groups) {
    const x0 = X(g.i0), x1 = X(g.i1);
    if (x1 - x0 > 1) {
      el("path", { d: `M${x0},${resTop - 4} V${resTop} H${x1} V${resTop - 4}`, fill: "none", stroke: "#a9a59c" }, rg);
    } else {
      el("line", { x1: x0, x2: x0, y1: resTop - 5, y2: resTop + 1, stroke: "#a9a59c" }, rg);
    }
    const ty = resTop + 12 + 14 * g.row;
    if (g.row > 0) el("line", { x1: (x0 + x1) / 2, x2: g.cx, y1: resTop + 1, y2: ty - 9, stroke: "#d6d3cc" }, rg);
    const t = el("text", { x: g.cx, y: ty, "text-anchor": "middle", "font-size": 10.5, fill: "#444" }, rg);
    t.textContent = g.label;
  }
  el("text", { x: W - m.r + 6, y: resTop + 12 + 14 * rowsEnd.length + 2, "text-anchor": "end" }, rg)
    .textContent = "path from donor (left) to acceptor (right), grouped by residue";

  // --- staircase: connectors at the running level between bars
  const conn = el("g", {}, svg);
  const lineAt = (x1, x2, v) => el("line", { x1, x2, y1: Y(v), y2: Y(v), stroke: "#8c887f", "stroke-width": 1 }, conn);
  for (let j = 0; j < n; j++) {
    const cx = X(j + 0.5);
    lineAt(j === 0 ? X(0) : X(j - 0.5) + barW / 2, cx - barW / 2, -segs[j].before);
  }
  lineAt(X(n - 0.5) + barW / 2, W - m.r + 6, end);
  for (const x of [X(0), X(n)]) {
    const v = x === X(0) ? 0 : end;
    el("circle", { cx: x, cy: Y(v), r: 3.2, fill: "#1d1d1f" }, conn);
  }
  el("text", { x: X(0) + 5, y: Y(0) - 6, "font-size": 10.5, fill: "#6b6b70" }, conn).textContent = "donor";

  // --- bars
  const bars = el("g", {}, svg);
  const weakest = fs.steps[fs.weakest];
  const hlKey = S.highlightEdge;
  segs.forEach((g, j) => {
    const cx = X(j + 0.5), x0 = cx - barW / 2;
    const gEl = el("g", {}, bars);
    // per-step fills, stacked
    for (const s of g.steps) {
      const y0 = Y(-s.before), y1 = Y(-s.after);
      el("rect", { x: x0, y: y0, width: barW, height: Math.max(0.8, y1 - y0), fill: costColour(s.cost) }, gEl);
    }
    for (const s of g.steps.slice(1)) {
      el("line", { x1: x0, x2: x0 + barW, y1: Y(-s.before), y2: Y(-s.before), stroke: "#1d1d1f", "stroke-opacity": 0.35, "stroke-width": 0.7 }, gEl);
    }
    const top = Y(-g.before), h = Math.max(0.8, Y(-g.after) - top);
    const isWeak = g.steps.includes(weakest);
    el("rect", { x: x0, y: top, width: barW, height: h, fill: "none", stroke: "#1d1d1f",
      "stroke-width": isWeak && !g.merged ? 2.4 : 1.1, "stroke-dasharray": DASH[g.code] || "" }, gEl);
    // highlighted edge (shared with the graph and 3D)
    for (const s of g.steps) {
      if (`${s.a}>${s.b}` !== hlKey) continue;
      const y0 = Y(-s.before), y1 = Y(-s.after);
      el("rect", { x: x0 - 3, y: y0 - 3, width: barW + 6, height: Math.max(0.8, y1 - y0) + 6, rx: 2,
        fill: "none", stroke: "#ff2d55", "stroke-width": 2.6 }, gEl);
    }
    // drop value inside the bar when there is room
    if (h >= 15 && barW >= 24) {
      const fill = Math.max(...g.steps.map((s) => s.cost)) > 1.1 ? "#fff" : "#1d1d1f";
      el("text", { x: cx, y: top + h / 2 + 3.5, "text-anchor": "middle", "font-size": 10, fill,
        style: "font-variant-numeric: tabular-nums" }, gEl).textContent = g.cost.toFixed(2);
    }
    // label under the bar: bond type (merged count), and distance for non-covalent jumps
    const lines = [];
    if (g.merged) lines.push(slot >= 40 ? `${g.steps.length} × cov` : `${g.steps.length}×`);
    else lines.push(slot >= 70 ? LADDER_BOND[g.code] : slot >= 34 ? LADDER_SHORT[g.code] : g.code === "c" ? "" : g.code === "h" ? "H" : "TS");
    if (!g.merged && g.code !== "c" && g.steps[0].dist != null && slot >= 30) lines.push(`${g.steps[0].dist.toFixed(1)} Å`);
    const below = Y(-g.after) + 12;
    lines.forEach((txt, i) => {
      if (!txt) return;
      el("text", { x: cx, y: below + 11 * i, "text-anchor": "middle", "font-size": 9.5,
        fill: g.code === "c" ? "#8c887f" : "#1d1d1f", "font-weight": g.code === "c" ? 400 : 600 }, gEl).textContent = txt;
    });
    // hit areas, one per step
    g.steps.forEach((s, i) => {
      const y0 = Y(-s.before), y1 = Y(-s.after);
      const pad = g.merged ? 0 : 6;
      const hit = el("rect", { x: X(j), y: (i === 0 ? y0 - pad : y0), width: slot,
        height: Math.max(4, y1 - y0) + (i === 0 ? pad : 0) + (i === g.steps.length - 1 ? pad : 0),
        fill: "transparent" }, gEl);
      hit.style.cursor = "pointer";
      const header = g.merged ? `${g.steps.length} covalent steps in ${ladderResLabel(resKeyOf(s.a))}, ` +
        `together ${g.cost.toFixed(3)} (${(100 * g.cost / fs.total).toFixed(1)}%); step ${i + 1} of ${g.steps.length}:` : "";
      hit.addEventListener("mousemove", (evt) => showTip(evt, ladderStepTip(s, fs, header)));
      hit.addEventListener("mouseleave", hideTip);
      hit.addEventListener("click", () => {
        const key = `${s.a}>${s.b}`;
        S.highlightEdge = S.highlightEdge === key ? null : key;
        hideTip();
        renderGraph(); renderLadder(); update3D();
      });
    });
  });

  // --- bottleneck callout
  {
    const j = segs.findIndex((g) => g.steps.includes(weakest));
    const cx = X(j + 0.5), y = Y(-weakest.before) - 6;
    const txt = `bottleneck ${(100 * weakest.share).toFixed(0)}%`;
    // start at the bar's left edge: the space to its right at this level is
    // free because the staircase only goes down
    const tw = txt.length * 5.8;
    const tx = Math.min(W - m.r - tw, cx - barW / 2);
    el("text", { x: tx, y, "text-anchor": "start", "font-size": 10.5, "font-weight": 600, fill: "#1d1d1f" }, svg).textContent = txt;
  }

  // --- end value
  {
    const x = W - m.r + 12, y = Y(end);
    const g = el("g", {}, svg);
    el("text", { x, y: y - 16, "font-size": 10.5, fill: "#6b6b70" }, g).textContent = "acceptor: log₁₀ T_DA";
    el("text", { x, y: y + 2, "font-size": 15, "font-weight": 700, fill: "#1d1d1f" }, g).textContent = fmtLog(logT);
    el("text", { x, y: y + 17, "font-size": 10.5, fill: "#6b6b70" }, g).textContent = `T_DA = ${fmtSci(row[2])}`;
    if (Math.abs(end - logT) > 5e-3) {
      el("text", { x, y: y + 31, "font-size": 10.5, fill: "#c0392b" }, g).textContent = `Σ steps ${fmtLog(end)} (mismatch)`;
    }
  }

  // --- summary
  const by = { c: [0, 0], h: [0, 0], t: [0, 0] };
  for (const s of fs.steps) { by[s.code][0] += s.cost; by[s.code][1] += 1; }
  const parts = ["c", "h", "t"].filter((c) => by[c][1]).map((c) =>
    `<span class="lk">${LADDER_BOND[c]}</span> ${by[c][0].toFixed(2)} (${(100 * by[c][0] / fs.total).toFixed(0)}%, ` +
    `${by[c][1]} step${by[c][1] === 1 ? "" : "s"})`);
  const w = weakest;
  summary.innerHTML =
    `<div><b>Frame ${S.selected}</b> · ${fs.steps.length} steps · −log₁₀ T_DA = ${fs.total.toFixed(3)} = ${parts.join(" + ")}</div>` +
    `<div><b>Bottleneck</b> (largest single drop): ${atomLabel(w.a)} → ${atomLabel(w.b)} · ${LADDER_BOND[w.code]} · ` +
    `${w.dist != null ? w.dist.toFixed(2) + " Å" : "–"} · ε = ${fmtEps(w.eps)} · −log₁₀ ε = ${w.cost.toFixed(3)}, ` +
    `${(100 * w.share).toFixed(1)}% of −log₁₀ T_DA</div>`;

  // --- legend
  const add = (html) => { const s = document.createElement("span"); s.innerHTML = html; legend.appendChild(s); };
  for (const c of ["c", "h", "t"]) {
    add(`<svg width="16" height="14"><rect x="2" y="1" width="12" height="12" fill="${costColour(c === "c" ? 0.22 : c === "h" ? 0.5 : 1.5)}" ` +
      `stroke="#1d1d1f" stroke-width="1.1" stroke-dasharray="${DASH[c]}"/></svg> ${LADDER_BOND[c]} (${{ c: "cov", h: "H", t: "TS" }[c]})`);
  }
  const stops = [0, 0.25, 0.5, 0.75, 1].map((t) => `<stop offset="${t}" stop-color="${costColour(2 * t)}"/>`).join("");
  add(`<svg width="90" height="14"><defs><linearGradient id="ladder-grad">${stops}</linearGradient></defs>` +
    `<rect x="1" y="2" width="88" height="10" fill="url(#ladder-grad)" stroke="#cfccc5"/></svg> ` +
    `step cost −log₁₀ ε, 0 → ≥ 2 (ε 1 → ≤ 0.01)`);
  add(`bar height and number = drop in log₁₀; “n × cov” = n covalent bonds inside one residue, stacked`);
  add(`thick outline = bottleneck · <span style="color:#ff2d55">pink</span> = highlighted jump (click a bar)`);
}

// ------------------------------------------------------------------ coupling plot

function renderCoupling() {
  const svg = $("coupling");
  svg.innerHTML = "";
  const st = S.state;
  const rows = st.frames.filter((r) => r[2] && r[1] != null);
  const W = svg.clientWidth || 600, H = 240, m = { l: 52, r: 10, t: 10, b: 28 };
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  if (!rows.length) return;
  const t0 = st.run.t0_ps ?? 0, t1 = st.run.t0_ps != null ? st.run.t0_ps + (st.run.n_frames - 1) * st.run.dt_ps : 1;
  const ys = rows.map((r) => Math.log10(r[2]));
  const y0 = Math.floor(Math.min(...ys) * 2) / 2, y1 = Math.ceil(Math.max(...ys) * 2) / 2;
  const X = (t) => m.l + (t - t0) / ((t1 - t0) || 1) * (W - m.l - m.r);
  const Y = (v) => H - m.b - (v - y0) / ((y1 - y0) || 1) * (H - m.t - m.b);
  const ax = el("g", { class: "axis" }, svg);
  for (let v = y0; v <= y1 + 1e-9; v += 0.5) {
    el("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), "stroke-opacity": 0.5 }, ax);
    el("text", { x: m.l - 5, y: Y(v) + 3, "text-anchor": "end" }, ax).textContent = v.toFixed(1);
  }
  const ticks = 8;
  for (let i = 0; i <= ticks; i++) {
    const t = t0 + i * (t1 - t0) / ticks;
    el("text", { x: X(t), y: H - 10, "text-anchor": "middle" }, ax).textContent = (t / 1000).toFixed(0);
  }
  el("text", { x: W - m.r, y: H - 1, "text-anchor": "end" }, ax).textContent = "time (ns)";
  el("text", { x: 11, y: (H - m.b + m.t) / 2, transform: `rotate(-90 11 ${(H - m.b + m.t) / 2})`, "text-anchor": "middle" }, ax).textContent = "log₁₀ T_DA";
  if (S.window) el("rect", { x: X(S.window[0]), y: m.t, width: Math.max(1, X(S.window[1]) - X(S.window[0])), height: H - m.t - m.b, fill: "rgba(180,82,12,0.12)" }, svg);
  const g = el("g", {}, svg);
  for (const r of rows) {
    const faded = S.routeFilter != null && r[4] !== S.routeFilter;
    el("circle", { cx: X(r[1]), cy: Y(Math.log10(r[2])), r: r[0] === S.selected ? 5 : 2.6,
      fill: faded ? "#d8d5cf" : routeColour(r[4]), "fill-opacity": faded ? 0.6 : 0.85,
      stroke: r[0] === S.selected ? "#111" : "none", "stroke-width": 1.5 }, g);
  }
  // brushing and clicking
  let start = null, rect = null;
  svg.onmousedown = (evt) => {
    const bb = svg.getBoundingClientRect();
    start = (evt.clientX - bb.left) * W / bb.width;
    rect = el("rect", { x: start, y: m.t, width: 0, height: H - m.t - m.b, fill: "rgba(180,82,12,0.18)" }, svg);
  };
  svg.onmousemove = (evt) => {
    if (start == null) return;
    const bb = svg.getBoundingClientRect(), x = (evt.clientX - bb.left) * W / bb.width;
    rect.setAttribute("x", Math.min(start, x)); rect.setAttribute("width", Math.abs(x - start));
  };
  svg.onmouseup = (evt) => {
    if (start == null) return;
    const bb = svg.getBoundingClientRect(), x = (evt.clientX - bb.left) * W / bb.width;
    const inv = (px) => t0 + (px - m.l) / (W - m.l - m.r) * (t1 - t0);
    if (Math.abs(x - start) < 4) {
      const t = inv(x);
      let best = null;
      for (const r of rows) if (!best || Math.abs(r[1] - t) < Math.abs(best[1] - t)) best = r;
      if (best) select(best[0]);
    } else {
      S.window = [inv(Math.min(start, x)), inv(Math.max(start, x))];
      renderAll();
    }
    start = null;
  };
  svg.ondblclick = () => { S.window = null; renderAll(); };
}

// ------------------------------------------------------------------ routes

function renderRoutes() {
  const st = S.state, box = $("routes");
  const rows = (() => {
    let r = okFrames();
    if (S.window) r = r.filter((x) => x[1] >= S.window[0] && x[1] <= S.window[1]);
    return r;
  })();
  const counts = new Map(), logs = new Map();
  for (const r of rows) {
    counts.set(r[4], (counts.get(r[4]) || 0) + 1);
    if (!logs.has(r[4])) logs.set(r[4], []);
    logs.get(r[4]).push(Math.log10(r[2]));
  }
  const routes = [...st.routes].sort((a, b) => (counts.get(b.id) || 0) - (counts.get(a.id) || 0));
  let html = `<table><tr><th></th><th>route${S.window ? " (in time window)" : ""}</th><th class="num">frames</th><th class="num">%</th><th class="num">mean log₁₀ T_DA</th></tr>`;
  for (const r of routes) {
    const n = counts.get(r.id) || 0;
    if (!n && S.window) continue;
    const l = logs.get(r.id) || [];
    const mean = l.length ? (l.reduce((a, b) => a + b, 0) / l.length).toFixed(2) : "–";
    html += `<tr class="route ${S.routeFilter === r.id ? "on" : ""}" data-id="${r.id}"><td><span class="sw" style="background:${routeColour(r.id)}"></span></td>` +
      `<td>${r.label}</td><td class="num">${n}</td><td class="num">${(100 * n / (rows.length || 1)).toFixed(1)}</td><td class="num">${mean}</td></tr>`;
  }
  box.innerHTML = html + "</table>";
  box.querySelectorAll("tr.route").forEach((tr) => tr.addEventListener("click", () => {
    const id = Number(tr.dataset.id);
    S.routeFilter = S.routeFilter === id ? null : id;
    renderAll();
  }));
  renderRouteRaster(routes.slice(0, 8));
}

function renderRouteRaster(routes) {
  const canvas = $("route-raster"), st = S.state;
  const dpr = window.devicePixelRatio || 1;
  const rowH = 9, H = routes.length * rowH + 4, W = canvas.clientWidth;
  canvas.style.height = H + "px";
  canvas.width = W * dpr; canvas.height = H * dpr;
  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  const n = st.run.n_frames, cw = W / n;
  routes.forEach((r, i) => {
    ctx.fillStyle = "#f1efea";
    ctx.fillRect(0, i * rowH + 1, W, rowH - 2);
  });
  const idx = new Map(routes.map((r, i) => [r.id, i]));
  for (const row of okFrames()) {
    const i = idx.get(row[4]);
    if (i == null) continue;
    ctx.fillStyle = routeColour(row[4]);
    ctx.fillRect(row[0] * cw, i * rowH + 1, Math.max(cw, 1), rowH - 2);
  }
  canvas.title = "Route against time: one row per route (most frequent first), one column per frame.";
}

// ------------------------------------------------------------------ 3D

const V = { stage: null, comp: null, pathShape: null, ghostShape: null, driverShape: null,
  sceneLoaded: false, keyIndex: null, residues: null, frameShown: null, busy: false };

async function init3D() {
  const msg = $("viewer-msg");
  if (typeof NGL === "undefined") { msg.textContent = "3D viewer could not load."; return; }
  if (!S.state.has_coords) {
    msg.innerHTML = "No coordinates stored for this run.<br>New runs keep them automatically; for an older run use<br><code>ariadne coords RUNDIR</code>.";
    return;
  }
  const scene = await fetchScene();
  if (!scene) { msg.textContent = "No coordinates stored for this run yet."; return; }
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
    V.comp.removeAllRepresentations();
    V.comp.addRepresentation("cartoon", { sele: indexSel(ctxIdx), color: "#b9b6ae", opacity: 0.55, side: "front" });
    V.comp.addRepresentation("licorice", { sele: indexSel(resIdx), colorScheme: "element", radius: 0.12, opacity: 0.9 });
    V.comp.addRepresentation("line", { sele: indexSel(ctxIdx.filter((i) => !resIdx.includes(i))), colorValue: "#cfccc5", opacity: 0.35 });
    drawPathShape(coords, frame, pathIdx);
    await drawGhost();
    drawDriverShape(coords);
    V.comp.updateRepresentations({ position: true });
    if (recentre || V.frameShown == null) recentre3D(coords, pathIdx);
    V.frameShown = S.selected;
  } finally {
    V.busy = false;
    if (V.frameShown !== S.selected) setTimeout(() => update3D(), 0);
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
    shape.addCylinder(pt(a), pt(b), hexToRgb(hl ? "#ff2d55" : col[p[1][k]]), hl ? radius * 1.8 : radius,
      `${atomLabel(p[0][k - 1])} → ${atomLabel(p[0][k])} (${BOND_NAME[p[1][k]]})`);
  }
  for (const i of pathIdx) if (i != null) shape.addSphere(pt(i), [0.25, 0.25, 0.25], radius * 1.25, S.scene.keys[i]);
  // a highlighted jump that this frame does not use: draw it dashed
  if (S.highlightEdge && !p[0].some((_, k) => k && `${p[0][k - 1]}>${p[0][k]}` === S.highlightEdge)) {
    const [ea, eb] = S.highlightEdge.split(">").map(Number);
    const ia = V.keyIndex.get(S.state.atoms[ea][0]), ib = V.keyIndex.get(S.state.atoms[eb][0]);
    if (ia != null && ib != null) dashed(shape, pt(ia), pt(ib), [1, 0.18, 0.33], `${atomLabel(ea)} – ${atomLabel(eb)} (not used in this frame)`);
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
  if (!S.driver || !S.geometry) return;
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

// ------------------------------------------------------------------ drivers

async function refreshGeometry() {
  if (!S.state.has_coords) {
    $("drivers-note").textContent = "Needs stored coordinates (new runs keep them; for older runs: ariadne coords RUNDIR).";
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
  renderDrivers();
}

function renderDrivers() {
  const g = S.geometry;
  if (!g || !g.comparisons) return;
  $("drivers-note").textContent = `${g.frames.length} frames with coordinates. ${g.note}`;
  const sel = $("comparison");
  const prev = sel.value;
  sel.innerHTML = g.comparisons.map((c, i) => `<option value="${i}">${c.label} (${c.n_route} vs ${c.n_other})</option>`).join("");
  if (!g.comparisons.length) {
    $("drivers-table").innerHTML = "<p class='hint'>Not enough frames on more than one route yet.</p>";
    return;
  }
  sel.value = prev && Number(prev) < g.comparisons.length ? prev : String(S.comparison < g.comparisons.length ? S.comparison : 0);
  S.comparison = Number(sel.value);
  sel.onchange = () => { S.comparison = Number(sel.value); renderDrivers(); };
  const comp = g.comparisons[S.comparison];
  const byId = new Map(g.measures.map((m) => [m.id, m]));
  let html = "<table><tr><th>distance</th><th>separation (AUC)</th><th>route</th><th>other</th><th>rule</th></tr>";
  for (const e of comp.ranking) {
    const m = byId.get(e.id);
    const rule = `${e.direction === "shorter" ? "<" : ">"} ${e.threshold.toFixed(2)} Å`;
    html += `<tr class="row ${S.driver === e.id ? "on" : ""}" data-id="${e.id}"><td>${m.label}${m.kind === "jump" ? ` <span class="hint">(${(m.bond_type || "").replace("_", "-")} jump)</span>` : ""}</td>` +
      `<td><span class="aucbar" style="width:${Math.round((e.auc - 0.5) * 120)}px"></span>${e.auc.toFixed(2)}</td>` +
      `<td class="num">${e.median_route.toFixed(2)} Å</td><td class="num">${e.median_other.toFixed(2)} Å</td>` +
      `<td>${rule} <span class="hint">(${Math.round(100 * e.sensitivity)}% / ${Math.round(100 * e.specificity)}%)</span></td></tr>`;
  }
  $("drivers-table").innerHTML = html + "</table>";
  $("drivers-table").querySelectorAll("tr.row").forEach((tr) => tr.addEventListener("click", () => {
    S.driver = S.driver === tr.dataset.id ? null : tr.dataset.id;
    renderDrivers();
    if (V.sceneLoaded) fetchCoords(S.selected).then((c) => { if (c) { drawDriverShape(c); } });
  }));
  if (!S.driver && comp.ranking.length) S.driver = comp.ranking[0].id;
  renderDriverPlot(comp, byId.get(S.driver), comp.ranking.find((e) => e.id === S.driver));
}

function renderDriverPlot(comp, m, entry) {
  const svg = $("driver-plot");
  svg.innerHTML = "";
  if (!m || !entry) return;
  const g = S.geometry, vals = g.values[m.id];
  const W = svg.clientWidth || 500, H = 230, mg = { l: 50, r: 10, t: 10, b: 26 };
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  const v0 = Math.min(...vals), v1 = Math.max(...vals);
  const n = S.state.run.n_frames;
  const X = (f) => mg.l + f / Math.max(1, n - 1) * (W - mg.l - mg.r);
  const Y = (v) => H - mg.b - (v - v0) / ((v1 - v0) || 1) * (H - mg.t - mg.b);
  const ax = el("g", { class: "axis" }, svg);
  for (let i = 0; i <= 4; i++) {
    const v = v0 + i * (v1 - v0) / 4;
    el("line", { x1: mg.l, x2: W - mg.r, y1: Y(v), y2: Y(v), "stroke-opacity": 0.5 }, ax);
    el("text", { x: mg.l - 4, y: Y(v) + 3, "text-anchor": "end" }, ax).textContent = v.toFixed(1);
  }
  el("text", { x: W - mg.r, y: H - 4, "text-anchor": "end" }, ax).textContent = "frame";
  el("text", { x: 10, y: (H - mg.b + mg.t) / 2, transform: `rotate(-90 10 ${(H - mg.b + mg.t) / 2})`, "text-anchor": "middle" }, ax).textContent = "distance (Å)";
  el("line", { x1: mg.l, x2: W - mg.r, y1: Y(entry.threshold), y2: Y(entry.threshold), stroke: "#b4520c", "stroke-dasharray": "4 3" }, svg);
  g.frames.forEach((f, k) => {
    const r = g.routes[k];
    const inRoute = r === comp.route, inOther = comp.versus == null ? !inRoute : r === comp.versus;
    if (!inRoute && !inOther) return;
    el("circle", { cx: X(f), cy: Y(vals[k]), r: f === S.selected ? 4.5 : 2.3,
      fill: inRoute ? routeColour(comp.route) : "#9a968e", "fill-opacity": inRoute ? 0.9 : 0.55,
      stroke: f === S.selected ? "#111" : "none" }, svg);
  });
  $("driver-caption").innerHTML = `<b>${m.label}</b>: route frames (coloured) have a median of ${entry.median_route.toFixed(2)} Å, other frames (grey) ${entry.median_other.toFixed(2)} Å. ` +
    `The path takes this route when the distance is ${entry.direction} than ${entry.threshold.toFixed(2)} Å in ${Math.round(100 * entry.sensitivity)}% of its frames ` +
    `(and ${Math.round(100 * entry.specificity)}% of the other frames are on the other side). Shown as a blue dashed line in 3D.`;
}

// ------------------------------------------------------------------ selection

function select(frame) {
  S.selected = frame;
  renderStrip(); renderFrameInfo(); renderGraph(); renderLadder(); renderCoupling();
  if (S.geometry) renderDrivers();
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
  renderHeader(); renderStrip(); renderFrameInfo(); renderGraph(); renderLadder(); renderCoupling(); renderRoutes();
  if (S.geometry) renderDrivers();
}

// ------------------------------------------------------------------ wiring

function wire() {
  $("strip").addEventListener("click", (evt) => { const f = stripFrameAt(evt); if (f != null) select(f); });
  $("strip").addEventListener("mousemove", (evt) => {
    const f = stripFrameAt(evt);
    if (f == null) return;
    const row = framesById().get(f);
    const route = S.state.routes.find((r) => r.id === row[4]);
    showTip(evt, `frame ${f}${row[1] != null ? ` · ${(row[1] / 1000).toFixed(2)} ns` : ""}<br>` +
      (row[2] ? `log₁₀ T_DA ${Math.log10(row[2]).toFixed(2)}<br>` : ["", "no path<br>", "error<br>"][row[3]]) + (route ? route.label : ""));
  });
  $("strip").addEventListener("mouseleave", hideTip);
  $("prev").onclick = () => step(-1);
  $("next").onclick = () => step(1);
  $("play").onclick = togglePlay;
  $("strip-colour").onchange = (e) => { S.stripColour = e.target.value; renderStrip(); };
  for (const [id, key] of [["mode", "mode"], ["level", "level"]]) {
    $(id).querySelectorAll("button").forEach((b) => b.addEventListener("click", () => {
      S[key] = b.dataset.v;
      $(id).querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === b));
      renderGraph();
    }));
  }
  $("weight").onchange = (e) => { S.weight = e.target.value; renderGraph(); };
  $("pathonly").onchange = (e) => { S.pathOnly = e.target.checked; renderGraph(); };
  $("ghost").onchange = () => update3D();
  $("recenter").onclick = async () => {
    const c = await fetchCoords(S.selected);
    if (c) recentre3D(c, pathSceneIndices(S.selected) || []);
  };
  document.addEventListener("keydown", (e) => {
    if (e.target.tagName === "SELECT" || e.target.tagName === "INPUT") return;
    if (e.key === "ArrowLeft") { step(-1); e.preventDefault(); }
    if (e.key === "ArrowRight") { step(1); e.preventDefault(); }
    if (e.key === " ") { togglePlay(); e.preventDefault(); }
  });
  window.addEventListener("resize", () => renderAll());
}

async function poll(first = false) {
  let fresh = null;
  try { fresh = await fetchState(); } catch (e) { /* server gone: keep the last picture */ }
  if (fresh) {
    const hadCoords = S.state && S.state.has_coords;
    S.state = fresh;
    if (S.selected == null || !framesById().has(S.selected)) {
      const done = fresh.progress.done_in_order || [];
      S.selected = done.length ? done[0] : (fresh.frames[0] ? fresh.frames[0][0] : null);
    }
    renderAll();
    if (first || (!hadCoords && fresh.has_coords)) await init3D();
    else if (V.sceneLoaded) update3D();
    refreshGeometry();
  }
  if (!EMBED && !first) return;
}

(async function main() {
  wire();
  await poll(true);
  await initVMD();
  if (!EMBED) setInterval(() => poll(false), 2000);
})();
