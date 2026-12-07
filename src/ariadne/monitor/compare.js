"use strict";
/* ARIADNE comparison report: two finished runs, B against reference A.
   All numbers come from window.ARIADNE_COMPARE (written by `ariadne compare`);
   this file only lays them out. */

const D = window.ARIADNE_COMPARE;
const SVGNS = "http://www.w3.org/2000/svg";
const COL = ["#2f6db5", "#c2410c"];          // run A, run B
const TYPE_COLOUR = { c: "#6b7785", h: "#1f77b4", t: "#c2410c" };
const TYPE_NAME = { c: "covalent", h: "H-bond", t: "through-space" };
const SEM_RISE = 1.2;                          // same rule as the run report
const MINUS = "−";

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
function num(v, d = 2) { return v == null || !isFinite(v) ? "–" : v.toFixed(d).replace("-", MINUS); }
function signed(v, d = 2) { return v == null ? "–" : (v > 0 ? "+" : "") + num(v, d); }
function pct(x, d = 0) { return x == null ? "–" : `${(100 * x).toFixed(d)}%`; }
function ppNum(x, d = 0) {
  const t = (100 * x).toFixed(d);
  if (Number(t) === 0) return (0).toFixed(d);
  return (x > 0 ? "+" : "") + t.replace("-", MINUS);
}
function pp(x, d = 0) { return `${ppNum(x, d)} pp`; }
/** ×1.13; a third decimal when two would round to ×1.00 and hide which side of 1 it is. */
function ratio(l10, d = 2) {
  const v = 10 ** l10;
  return `×${v.toFixed(v.toFixed(d) === (1).toFixed(d) && l10 !== 0 ? d + 1 : d)}`;
}
function pval(p) {
  if (p == null) return "–";
  const floor = 2 / D.config.n_boot;
  return p < floor ? `< ${floor.toPrecision(1)}` : p < 0.001 ? p.toExponential(0) : p.toFixed(3);
}
function niceStep(range, target) {
  const raw = range / Math.max(1, target), p = 10 ** Math.floor(Math.log10(raw));
  for (const m of [1, 2, 2.5, 5, 10]) if (m * p >= raw) return m * p;
  return 10 * p;
}
function stepDecimals(step) {
  for (let d = 0; d < 6; d++) if (Math.abs(Math.round(step * 10 ** d) - step * 10 ** d) < 1e-6) return d;
  return 6;
}
function quantile(sorted, q) {
  const p = q * (sorted.length - 1), lo = Math.floor(p), hi = Math.min(lo + 1, sorted.length - 1);
  return sorted[lo] + (sorted[hi] - sorted[lo]) * (p - lo);
}
function svgSize(svg, defH) {
  const W = svg.clientWidth || svg.parentNode.clientWidth || 600;
  const H = svg.clientHeight || defH;
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  return [W, H];
}
function yTitle(ax, H, m, text) {
  const cy = (H - m.b + m.t) / 2;
  txt(ax, 12, cy, text, { transform: `rotate(-90 12 ${cy})`, "text-anchor": "middle" });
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
function onTip(node, html) {
  node.addEventListener("mousemove", (e) => showTip(e, html));
  node.addEventListener("mouseleave", hideTip);
}

const A = D.runs[0], B = D.runs[1];
const NA = esc(A.name), NB = esc(B.name);
const MAIN = String(D.config.main_block_ns);
const BLOCKS = D.config.blocks_ns.map(String);
const row = (k) => D.rows[k];
function keyDot(i) { return `<span class="key" style="background:${COL[i]}"></span>`; }
function runLegend(id) { $(id).innerHTML = `<span>${keyDot(0)}${NA} (reference)</span><span>${keyDot(1)}${NB}</span>`; }

/** "holds at 2 · 5 · 10 ns" chips. */
function holds(r) {
  return `<span class="holds" title="Does the 95% interval exclude no change at this bootstrap block length?">` +
    BLOCKS.map((b) => `<span class="${r.holds[b] ? "y" : "n"}">${b} ns ${r.holds[b] ? "✓" : "✗"}</span>`).join("") + "</span>";
}

function blockWarning(s) {
  if (!s.block_sem || !s.ci95) return null;
  const at = s.block_sem.filter(([ns]) => ns <= s.block_ns + 1e-9);
  const last = s.block_sem[s.block_sem.length - 1];
  if (!at.length || last[0] <= s.block_ns) return null;
  const ref = at[at.length - 1];
  if (last[1] < SEM_RISE * ref[1]) return null;
  return { from: ref, to: last, factor: last[1] / ref[1] };
}

// ------------------------------------------------------------------ header and answers

function renderHeader() {
  document.title = `ARIADNE: ${A.name} vs ${B.name}`;
  $("cmp-title").textContent = `${B.name} against ${A.name}`;
  $("cmp-sub").textContent = `${A.donor} → ${A.acceptor} · ${A.n} and ${B.n} frames · ratios are ${B.name}/${A.name}, differences ${B.name} − ${A.name}`;
}

function renderAnswers() {
  const t2 = row("log10_ratio_mean_T2"), gm = row("diff_mean_log10_T"), coh = row("diff_coherence");
  const ci = (r, f) => `95% CI ${f(r.ci[MAIN][0])} to ${f(r.ci[MAIN][1])} (${MAIN} ns blocks)`;
  const r2 = (v) => (10 ** v).toFixed(2);
  const trim = B.log10_mean_T2_trimmed - A.log10_mean_T2_trimmed;
  const cards = [];
  cards.push(`<div><h2>Rate-weighted coupling ⟨T_DA²⟩</h2>
    <div class="big">${ratio(t2.estimate)}</div><div class="ci">${ci(t2, r2)}</div>
    <p>${holds(t2)}</p>
    <p>A Pathways rate goes as T_DA², so this is the change in rate the trajectories predict. Without each run's strongest ${pct(D.config.trim_top)} of frames: ${ratio(trim)}.</p></div>`);
  cards.push(`<div><h2>Typical coupling (geometric mean)</h2>
    <div class="big">${ratio(gm.estimate)}</div><div class="ci">${ci(gm, r2)}</div>
    <p>${holds(gm)}</p>
    <p>The coupling of a typical frame. ${D.has_distance ? `At equal donor–acceptor distance: ${ratio(row("effect_at_equal_r").estimate)} (${r2(row("effect_at_equal_r").ci[MAIN][0])} to ${r2(row("effect_at_equal_r").ci[MAIN][1])}).` : ""}</p></div>`);
  const sig = D.occupancy.filter((o) => o.p_holm < D.config.alpha).sort((x, y) => Math.abs(y.estimate) - Math.abs(x.estimate));
  // residues whose name differs between the runs (the mutation) come first, significant or not
  const renamedKeys = new Set(D.renamed.map((r) => r.split(" ")[0]));
  const pinned = D.occupancy.filter((o) => renamedKeys.has(o.key));
  const shown = pinned.concat(sig.filter((o) => !renamedKeys.has(o.key))).slice(0, 4);
  const tops = shown.map((o) => `<li>${esc(o.label)}: ${pct(o.a)} → ${pct(o.b)}${o.p_holm < D.config.alpha ? "" : " (within chance)"}</li>`).join("");
  cards.push(`<div><h2>Rerouting</h2>
    <div class="big">${sig.length} of ${D.occupancy.length}</div><div class="ci">residues tested change how often they are on the best path (Holm-corrected p &lt; ${D.config.alpha})</div>
    ${tops ? `<ul>${tops}</ul>` : "<p>No residue changes beyond chance.</p>"}</div>`);
  cards.push(`<div><h2>Coherence ⟨T⟩²/⟨T²⟩</h2>
    <div class="big">${num(A.per_run.coherence)} → ${num(B.per_run.coherence)}</div><div class="ci">difference ${signed(coh.estimate)}, ${ci(coh, (v) => num(v))}</div>
    <p>${holds(coh)}</p>
    <p>1 means every frame couples alike; lower means a few strong frames carry ⟨T²⟩ (top ${pct(D.config.trim_top)} of frames: ${pct(A.stats.share_T2_top)} in ${NA}, ${pct(B.stats.share_T2_top)} in ${NB}).</p></div>`);
  $("answers").innerHTML = cards.join("");
  const warn = [A, B].map((r) => [r, blockWarning(r.stats)]).filter(([, w]) => w);
  const notes = [];
  if (warn.length) {
    notes.push(`The standard error is still rising beyond the ${MAIN} ns blocks in ${warn.map(([r, w]) => `${esc(r.name)} (×${w.factor.toFixed(1)} by ${w.to[0]} ns)`).join(" and ")}, ` +
      `so ${MAIN} ns intervals are likely too narrow; trust a difference that holds at ${BLOCKS[BLOCKS.length - 1]} ns blocks more.`);
  }
  notes.push(`One trajectory per system: the intervals are sampling noise within these trajectories, not the spread between independent replicas.`);
  for (const n of D.notes) notes.push(esc(n));
  $("answers-note").innerHTML = notes.join(" ");
}

// ------------------------------------------------------------------ forest

const GROUPS = [
  { title: "Coupling, ratio " + B.name + "/" + A.name + " (log scale)", ratio: true, rows: [
    ["log10_ratio_mean_T2", "⟨T_DA²⟩ (rate-weighted)"], ["log10_ratio_mean_T", "⟨T_DA⟩"],
    ["diff_mean_log10_T", "geometric mean"], ["effect_at_equal_r", "geometric mean at equal D–A distance"]] },
  { title: "Spread of coupling", rows: [["diff_coherence", "coherence ⟨T⟩²/⟨T²⟩"], ["diff_sd_log10_T", "SD of log₁₀ T_DA"]] },
  { title: "Donor–acceptor distance (Å)", rows: [["diff_r_da", "mean D–A distance"]] },
  { title: "Path make-up (steps per path)", rows: [["diff_n_steps", "all steps"], ["diff_n_h", "H-bond steps"], ["diff_n_t", "through-space jumps"]] },
  { title: "Decay budget (log₁₀ per path; positive is less decay)", rows: [["diff_cost_c", "covalent steps"], ["diff_cost_h", "H-bond steps"], ["diff_cost_t", "through-space jumps"], ["diff_worst_cost", "worst single step"]] },
];

function renderForest() {
  $("forest-hint").innerHTML = `Each row: the estimate (dot) with its 95% interval at ${MAIN} ns blocks (thick bar), and at ` +
    `${BLOCKS.filter((b) => b !== MAIN).join(" and ")} ns blocks (thin bars above and below). The chips say whether the interval excludes no change at each block length.`;
  const host = $("forest");
  host.innerHTML = "";
  for (const g of GROUPS) {
    const rows = g.rows.filter(([k]) => D.rows[k]);
    if (!rows.length) continue;
    const box = document.createElement("div");
    box.className = "fg";
    box.innerHTML = `<h3>${esc(g.title)}</h3>`;
    host.appendChild(box);
    let lo = 0, hi = 0;
    for (const [k] of rows) for (const b of BLOCKS) { lo = Math.min(lo, D.rows[k].ci[b][0]); hi = Math.max(hi, D.rows[k].ci[b][1]); }
    const pad = (hi - lo) * 0.06 || 0.05;
    lo -= pad; hi += pad;
    const fmt = g.ratio ? (v) => ratio(v) : (v) => signed(v, Math.abs(v) < 0.2 ? 3 : 2);
    const svgs = [];
    for (const [k, label] of rows) {
      const r = D.rows[k];
      const div = document.createElement("div");
      div.className = "fr";
      const c = r.ci[MAIN];
      div.innerHTML = `<div>${esc(label)}</div><div class="v"><b>${fmt(r.estimate)}</b><small>${fmt(c[0])} to ${fmt(c[1])}</small></div>`;
      const svg = el("svg", {}, div);
      const h = document.createElement("div");
      h.innerHTML = holds(r);
      div.appendChild(h.firstChild);
      box.appendChild(div);
      svgs.push([svg, r, label, fmt]);
    }
    const axdiv = document.createElement("div");
    axdiv.className = "fr ax";
    axdiv.innerHTML = "<div></div><div></div>";
    const axsvg = el("svg", {}, axdiv);
    axdiv.appendChild(document.createElement("div"));
    box.appendChild(axdiv);
    requestAnimationFrame(() => {
      for (const [svg, r, label, fmtv] of svgs) drawForestRow(svg, r, lo, hi, label, fmtv);
      drawForestAxis(axsvg, lo, hi, g.ratio);
    });
  }
}

function forestX(W, lo, hi) { const m = 8; return (v) => m + (v - lo) / (hi - lo) * (W - 2 * m); }

function drawForestRow(svg, r, lo, hi, label, fmt) {
  svg.innerHTML = "";
  const [W, H] = svgSize(svg, 34);
  const X = forestX(W, lo, hi);
  el("line", { x1: X(0), x2: X(0), y1: 0, y2: H, stroke: "#9a978f", "stroke-dasharray": "3 3" }, svg);
  const others = BLOCKS.filter((b) => b !== MAIN);
  const ys = [H / 2 - 9, H / 2 + 9];
  others.forEach((b, i) => {
    const [a, z] = r.ci[b];
    el("line", { x1: X(a), x2: X(z), y1: ys[i % 2], y2: ys[i % 2], stroke: "#8c8a85", "stroke-width": 1.5 }, svg);
  });
  const [a, z] = r.ci[MAIN];
  const strong = r.holds[MAIN];
  el("line", { x1: X(a), x2: X(z), y1: H / 2, y2: H / 2, stroke: strong ? "#1d1d1f" : "#8c8a85", "stroke-width": 5, "stroke-linecap": "round" }, svg);
  el("circle", { cx: X(r.estimate), cy: H / 2, r: 5, fill: "#fff", stroke: "#1d1d1f", "stroke-width": 2 }, svg);
  const hit = el("rect", { x: 0, y: 0, width: W, height: H, fill: "transparent" }, svg);
  onTip(hit, `<b>${esc(label)}</b><br>estimate ${fmt(r.estimate)}<br>` +
    BLOCKS.map((b) => `${b} ns blocks: ${fmt(r.ci[b][0])} to ${fmt(r.ci[b][1])}`).join("<br>"));
}

function drawForestAxis(svg, lo, hi, isRatio) {
  svg.innerHTML = "";
  const [W] = svgSize(svg, 22);
  const X = forestX(W, lo, hi);
  const ax = el("g", { class: "axis" }, svg);
  let ticks;
  if (isRatio) {
    const cands = [0.25, 0.33, 0.5, 0.67, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 2, 3, 4, 5, 10];
    ticks = cands.map((v) => [Math.log10(v), `×${v}`]).filter(([l]) => l >= lo && l <= hi);
  } else {
    const st = niceStep(hi - lo, 5), d = stepDecimals(st);
    ticks = [];
    for (let v = Math.ceil(lo / st) * st; v <= hi + 1e-12; v += st) ticks.push([v, (Math.abs(v) < 1e-12 ? 0 : v).toFixed(d).replace("-", MINUS)]);
  }
  let last = -1e9;
  for (const [v, label] of ticks) {
    const x = X(v);
    if (x - last < 34 || x < 14 || x > W - 14) continue;
    el("line", { x1: x, x2: x, y1: 0, y2: 4 }, ax);
    txt(ax, x, 15, label, { "text-anchor": "middle" });
    last = x;
  }
}

// ------------------------------------------------------------------ distributions

function renderHist() {
  runLegend("dist-legend");
  const svg = $("hist2");
  svg.innerHTML = "";
  const [W, H] = svgSize(svg, 260);
  const m = { l: 52, r: 14, t: 12, b: 38 };
  const all = A.y.concat(B.y);
  const lo = Math.min(...all), hi = Math.max(...all);
  const nb = Math.max(12, Math.min(48, Math.round(Math.sqrt(Math.min(A.y.length, B.y.length)) * 1.2)));
  const w = (hi - lo) / nb || 1;
  const dens = [A, B].map((r) => {
    const c = new Array(nb).fill(0);
    for (const v of r.y) c[Math.min(nb - 1, Math.floor((v - lo) / w))]++;
    return c.map((v) => v / r.y.length / w);
  });
  const ymax = Math.max(...dens.flat()) * 1.1;
  const X = (v) => m.l + (v - lo) / (hi - lo) * (W - m.l - m.r);
  const Y = (v) => H - m.b - v / ymax * (H - m.t - m.b);
  const ax = el("g", { class: "axis" }, svg);
  const xs = niceStep(hi - lo, Math.max(3, Math.floor((W - m.l - m.r) / 70))), xd = stepDecimals(xs);
  for (let v = Math.ceil(lo / xs) * xs; v <= hi + 1e-12; v += xs) {
    el("line", { x1: X(v), x2: X(v), y1: H - m.b, y2: H - m.b + 4 }, ax);
    txt(ax, X(v), H - m.b + 16, v.toFixed(xd).replace("-", MINUS), { "text-anchor": "middle" });
  }
  txt(ax, (m.l + W - m.r) / 2, H - 4, "log₁₀ T_DA", { "text-anchor": "middle" });
  const ys = niceStep(ymax, 4);
  for (let v = 0; v <= ymax + 1e-12; v += ys) {
    el("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), "stroke-opacity": 0.5 }, ax);
    txt(ax, m.l - 5, Y(v) + 3, v.toFixed(stepDecimals(ys)), { "text-anchor": "end" });
  }
  yTitle(ax, H, m, "density");
  dens.forEach((d, i) => {
    let p = `M${X(lo)},${Y(0)}`;
    d.forEach((v, k) => { p += `L${X(lo + k * w)},${Y(v)}L${X(lo + (k + 1) * w)},${Y(v)}`; });
    p += `L${X(hi)},${Y(0)}`;
    el("path", { d: p, fill: COL[i], "fill-opacity": 0.13, stroke: COL[i], "stroke-width": 1.6 }, svg);
  });
  [A, B].forEach((r, i) => {
    const x = X(r.per_run.mean_log10_T);
    el("line", { x1: x, x2: x, y1: m.t, y2: H - m.b, stroke: COL[i], "stroke-width": 1.5, "stroke-dasharray": "5 3" }, svg);
  });
}

// ------------------------------------------------------------------ rerouting

function renderOcc() {
  runLegend("occ-legend");
  $("occ-hint").innerHTML = `Share of frames whose best path visits each residue, for residues on at least ${pct(D.config.test_min_share)} of paths in either run. ` +
    `Intervals at ${MAIN} ns blocks; p from the bootstrap, Holm-corrected over the ${D.occupancy.length} residues. Grey rows do not pass p &lt; ${D.config.alpha}.`;
  const host = $("occ");
  host.innerHTML = `<div class="dr head"><div>residue</div><div>share of frames, 0–100%</div><div>difference (95% CI)</div><div>p (Holm)</div></div>`;
  const rows = D.occupancy.slice().sort((x, y) => y.estimate - x.estimate);
  const items = [];
  for (const o of rows) {
    const div = document.createElement("div");
    const sig = o.p_holm < D.config.alpha;
    div.className = "dr" + (sig ? "" : " weak");
    const c = o.ci[MAIN];
    div.innerHTML = `<div><b>${esc(o.label)}</b></div>`;
    const svg = el("svg", {}, div);
    div.insertAdjacentHTML("beforeend", `<div class="v">${pp(o.estimate)} <span class="muted">(${ppNum(c[0])} to ${ppNum(c[1])})</span></div><div class="v">${pval(o.p_holm)}</div>`);
    host.appendChild(div);
    items.push([svg, o]);
  }
  requestAnimationFrame(() => {
    for (const [svg, o] of items) {
      svg.innerHTML = "";
      const [W, H] = svgSize(svg, 22);
      const X = (v) => 6 + v * (W - 12);
      for (const q of [0, 0.25, 0.5, 0.75, 1]) el("line", { x1: X(q), x2: X(q), y1: 3, y2: H - 3, stroke: "#eeece6" }, svg);
      el("line", { x1: X(o.a), x2: X(o.b), y1: H / 2, y2: H / 2, stroke: "#b9b6ae", "stroke-width": 3 }, svg);
      el("circle", { cx: X(o.a), cy: H / 2, r: 5, fill: COL[0] }, svg);
      el("circle", { cx: X(o.b), cy: H / 2, r: 5, fill: COL[1] }, svg);
      const hit = el("rect", { x: 0, y: 0, width: W, height: H, fill: "transparent" }, svg);
      onTip(hit, `<b>${esc(o.label)}</b><br>${NA}: ${pct(o.a, 1)} of frames<br>${NB}: ${pct(o.b, 1)} of frames`);
    }
  });
  const foot = [];
  if (D.always_on_path.length) foot.push(`On every best path of both runs: ${D.always_on_path.map(esc).join(", ")}.`);
  if (D.renamed.length) foot.push(`Residues whose names differ between the runs (shown as A / B): ${D.renamed.map(esc).join(", ")}. Residues are matched by segment and number.`);
  $("occ-foot").innerHTML = foot.join(" ");
}

// ------------------------------------------------------------------ distance

function renderScatter() {
  const svg = $("scatter");
  if (!D.has_distance) {
    svg.style.display = "none";
    $("r-text").textContent = "Not available: " + D.notes.join(" ");
    return;
  }
  runLegend("r-legend");
  svg.innerHTML = "";
  const [W, H] = svgSize(svg, 340);
  const m = { l: 56, r: 14, t: 12, b: 40 };
  const rs = A.r_da.concat(B.r_da), ys = A.y.concat(B.y);
  const x0 = Math.min(...rs), x1 = Math.max(...rs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  const X = (v) => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r);
  const Y = (v) => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
  const ax = el("g", { class: "axis" }, svg);
  const xs = niceStep(x1 - x0, Math.max(3, Math.floor((W - m.l - m.r) / 70)));
  for (let v = Math.ceil(x0 / xs) * xs; v <= x1 + 1e-9; v += xs) {
    el("line", { x1: X(v), x2: X(v), y1: m.t, y2: H - m.b, "stroke-opacity": 0.4 }, ax);
    txt(ax, X(v), H - m.b + 16, v.toFixed(stepDecimals(xs)), { "text-anchor": "middle" });
  }
  txt(ax, (m.l + W - m.r) / 2, H - 4, "donor–acceptor distance (Å)", { "text-anchor": "middle" });
  const yst = niceStep(y1 - y0, 5);
  for (let v = Math.ceil(y0 / yst) * yst; v <= y1 + 1e-9; v += yst) {
    el("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), "stroke-opacity": 0.4 }, ax);
    txt(ax, m.l - 5, Y(v) + 3, v.toFixed(stepDecimals(yst)).replace("-", MINUS), { "text-anchor": "end" });
  }
  yTitle(ax, H, m, "log₁₀ T_DA");
  [A, B].forEach((r, i) => {
    const g = el("g", { fill: COL[i], "fill-opacity": 0.28 }, svg);
    for (let k = 0; k < r.r_da.length; k++) el("circle", { cx: X(r.r_da[k]), cy: Y(r.y[k]), r: 2 }, g);
  });
  [A, B].forEach((r, i) => {
    const s = r.r_da.slice().sort((p, q) => p - q);
    const a = quantile(s, 0.02), z = quantile(s, 0.98);
    const f = (x) => r.per_run.mean_log10_T + r.per_run.slope * (x - r.per_run.mean_r_da);
    el("line", { x1: X(a), x2: X(z), y1: Y(f(a)), y2: Y(f(z)), stroke: "#fff", "stroke-width": 5 }, svg);
    el("line", { x1: X(a), x2: X(z), y1: Y(f(a)), y2: Y(f(z)), stroke: COL[i], "stroke-width": 2.5 }, svg);
  });
  const dr = row("diff_r_da"), eq = row("effect_at_equal_r"), sa = row("slope_a"), sb = row("slope_b");
  const c = (r, d) => `${num(r.ci[MAIN][0], d)} to ${num(r.ci[MAIN][1], d)}`;
  const closer = dr.estimate < 0;
  $("r-text").innerHTML =
    `${NB} holds the donor and acceptor ${num(Math.abs(dr.estimate))} Å ${closer ? "closer" : "further apart"} on average (difference ${signed(dr.estimate)} Å, 95% CI ${c(dr, 2)}). ` +
    `Within a run, log₁₀ T_DA changes by ${num(sa.estimate, 3)} per Å in ${NA} (${c(sa, 3)}) and ${num(sb.estimate, 3)} per Å in ${NB} (${c(sb, 3)}). ` +
    `With a common slope (${num(row("pooled_slope").estimate, 3)} per Å), ${NB} couples ${ratio(eq.estimate)} as well as ${NA} at equal distance ` +
    `(95% CI ${ratio(eq.ci[MAIN][0])} to ${ratio(eq.ci[MAIN][1])}; ${eq.holds[MAIN] ? "excludes" : "includes"} no change). ` +
    `The slopes differ between the runs, so a single common slope is an approximation.`;
}

// ------------------------------------------------------------------ bottlenecks

function renderNecks() {
  if (!D.has_distance) {
    $("worst-runs").innerHTML = `<p class="note">${D.notes.map(esc).join(" ")}</p>`;
    return;
  }
  $("worst-runs").innerHTML = [A, B].map((r, i) => {
    const rows = r.worst_top.map((w) => `<div class="oc"><div>${esc(w.label)}</div>` +
      `<div class="t"><div class="f" style="width:${(100 * w.share).toFixed(1)}%;background:${COL[i]}"></div></div><div class="v">${pct(w.share)}</div></div>`).join("");
    return `<div class="wl"><h3>${keyDot(i)}${esc(r.name)}: most common worst steps</h3>${rows}</div>`;
  }).join("");
  const tests = D.worst.slice().sort((x, y) => y.estimate - x.estimate);
  $("worst-tests").innerHTML = tests.length ? `<table class="t"><tr><th>worst step</th><th class="num">${NA}</th><th class="num">${NB}</th>` +
    `<th class="num">difference (95% CI)</th><th class="num">p (Holm)</th></tr>` +
    tests.map((w) => `<tr${w.p_holm < D.config.alpha ? "" : ' class="muted"'}><td>${esc(w.label)}</td><td class="num">${pct(w.a)}</td><td class="num">${pct(w.b)}</td>` +
      `<td class="num">${pp(w.estimate)} (${ppNum(w.ci[MAIN][0])} to ${ppNum(w.ci[MAIN][1])})</td><td class="num">${pval(w.p_holm)}</td></tr>`).join("") + "</table>" +
    `<p class="more">Worst steps that are the worst step in at least ${pct(D.config.test_min_share)} of frames of either run; Holm-corrected over these ${tests.length}.</p>` : "";
  const tot = Math.max(...[A, B].map((r) => -(r.per_run.cost_c + r.per_run.cost_h + r.per_run.cost_t)));
  $("budget2").innerHTML = [A, B].map((r, i) => {
    const segs = ["c", "h", "t"].map((k) => {
      const v = -r.per_run["cost_" + k];
      return `<span style="width:${(100 * v / tot).toFixed(2)}%;background:${TYPE_COLOUR[k]}" title="${TYPE_NAME[k]}: ${num(-v)}">${TYPE_NAME[k]} ${num(-v, 1)}</span>`;
    }).join("");
    return `<div class="bud"><div>${keyDot(i)}${esc(r.name)}</div><div class="stack">${segs}</div></div>`;
  }).join("") + `<p class="more">Bar length is the mean total decay, −log₁₀ T_DA: ${num(-A.per_run.mean_log10_T)} in ${NA}, ${num(-B.per_run.mean_log10_T)} in ${NB}. ` +
    `The differences, with intervals, are in the last group of All differences.</p>`;
}

// ------------------------------------------------------------------ trust

function renderTrust() {
  $("trust-text").innerHTML = `Each system is one trajectory, so the comparison rests on how many independent samples each trajectory holds, not on the number of frames. ` +
    `N_eff counts them two ways: from the integrated autocorrelation time (Sokal window), which sees fast correlations, and from block averaging at the longest block, which also sees slow drifts. ` +
    `Where the two disagree, believe the smaller. A second replica of each system would test what one trajectory cannot: whether the runs started in states that differ by chance.`;
  const s = [A.stats, B.stats];
  const tr = (label, f) => `<tr><td>${label}</td>${s.map((x, i) => `<td class="num">${f(x, i)}</td>`).join("")}</tr>`;
  $("trust-table").innerHTML = `<table class="t"><tr><th></th><th class="num">${keyDot(0)}${NA}</th><th class="num">${keyDot(1)}${NB}</th></tr>` +
    tr("frames with a path", (x) => x.n) +
    tr("time between analysed frames", (x, i) => `${num(1000 * (D.runs[i].time_ns[1] - D.runs[i].time_ns[0]), 0)} ps`) +
    tr("autocorrelation time τ_int of log₁₀ T_DA", (x) => `${num(x.tau_int_ns, 3)} ns`) +
    tr("N_eff from τ_int", (x) => num(x.n_eff_sokal, 0)) +
    tr("N_eff from block averaging", (x) => `${num(x.n_eff_block, 0)} <span class="muted">(${x.block_for_n_eff_ns} ns blocks)</span>`) +
    tr("mean log₁₀ T_DA, first vs second half", (x) => `${num(x.first_half_mean_log10_T, 3)} vs ${num(x.second_half_mean_log10_T, 3)}`) +
    tr(`share of ⟨T²⟩ from the top ${pct(D.config.trim_top)} of frames`, (x) => pct(x.share_T2_top)) + "</table>";
  const warn = [A, B].map((r) => [r, blockWarning(r.stats)]).filter(([, w]) => w);
  $("trust-warn").innerHTML = warn.map(([r, w]) => `${esc(r.name)}: the standard error rises from ${w.from[1].toFixed(4)} at ${w.from[0]} ns to ${w.to[1].toFixed(4)} at ${w.to[0]} ns blocks (×${w.factor.toFixed(1)}), ` +
    `so correlations outlast the ${MAIN} ns blocks.`).join("<br>");
  runLegend("sem-legend");
  const svg = $("sem2");
  svg.innerHTML = "";
  const [W, H] = svgSize(svg, 250);
  const m = { l: 58, r: 14, t: 14, b: 40 };
  const pts = [A, B].map((r) => r.stats.block_sem);
  const xsAll = pts.flat().map((p) => p[0]);
  const lx0 = Math.log10(Math.min(...xsAll)), lx1 = Math.log10(Math.max(...xsAll));
  const ymax = Math.max(...pts.flat().map((p) => p[1])) * 1.15;
  const X = (ns) => m.l + (Math.log10(ns) - lx0) / ((lx1 - lx0) || 1) * (W - m.l - m.r);
  const Y = (v) => H - m.b - v / ymax * (H - m.t - m.b);
  const ax = el("g", { class: "axis" }, svg);
  const ys = niceStep(ymax, 4);
  for (let v = 0; v <= ymax + 1e-12; v += ys) {
    el("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), "stroke-opacity": 0.5 }, ax);
    txt(ax, m.l - 5, Y(v) + 3, v.toFixed(stepDecimals(ys)), { "text-anchor": "end" });
  }
  let lastX = -1e9;
  for (const ns of [...new Set(xsAll)].sort((p, q) => p - q)) {
    if (X(ns) - lastX < 26) continue;
    txt(ax, X(ns), H - m.b + 15, ns >= 1 ? String(ns) : ns.toFixed(1), { "text-anchor": "middle" });
    lastX = X(ns);
  }
  txt(ax, (m.l + W - m.r) / 2, H - m.b + 32, "block length (ns, log scale)", { "text-anchor": "middle" });
  yTitle(ax, H, m, "SEM of mean log₁₀ T_DA");
  for (const b of BLOCKS) {
    const bx = X(Number(b));
    el("line", { x1: bx, x2: bx, y1: m.t, y2: H - m.b, stroke: "#b4520c", "stroke-dasharray": b === MAIN ? "4 3" : "1 3" }, svg);
  }
  const mx = X(Number(MAIN)), right = mx + 130 > W - m.r;
  txt(svg, right ? mx - 4 : mx + 4, m.t + 10, `main blocks, ${MAIN} ns`, { "font-size": 11, fill: "#b4520c", class: "lbl", "text-anchor": right ? "end" : "start" });
  pts.forEach((p, i) => {
    el("path", { d: p.map((q, k) => `${k ? "L" : "M"}${X(q[0])},${Y(q[1])}`).join(""), fill: "none", stroke: COL[i], "stroke-width": 1.8 }, svg);
    for (const [ns, v] of p) {
      const c = el("circle", { cx: X(ns), cy: Y(v), r: 3.5, fill: COL[i] }, svg);
      onTip(c, `${esc(D.runs[i].name)}, blocks of ${ns} ns: SEM ${v.toFixed(4)}`);
    }
  });
}

// ------------------------------------------------------------------ methods and provenance

function vmdVersion(s) { const m = s && /version\s+([\d.]+)/.exec(s); return m ? ` ${m[1]}` : ""; }

function methodsText() {
  const p = A.params, d = A.details, c = D.config;
  const span = (r) => {
    const t = r.time_ns;
    return `${t[0].toFixed(1)}–${t[t.length - 1].toFixed(1)} ns`;
  };
  const parts = [];
  parts.push(`Electron tunnelling pathways from the donor (${p.donor}) to the acceptor (${p.acceptor}) were computed with the Pathways model ` +
    `(${d.plugin || "Pathways plugin"} for VMD${vmdVersion(d.vmd)}, driven by ARIADNE) with identical parameters for ${A.name} (${A.n} frames, ${span(A)}) and ${B.name} (${B.n} frames, ${span(B)}), one trajectory each.`);
  parts.push(`Differences are ${B.name} minus ${A.name}; ratios of ⟨T_DA⟩, ⟨T_DA²⟩ and the geometric mean of T_DA are ${B.name}/${A.name}. ` +
    `95% percentile intervals come from a circular moving-block bootstrap of each run separately (${c.n_boot} resamples, seeds ${c.seed_a} and ${c.seed_b}), ` +
    `with blocks of ${c.main_block_ns} ns and, as a check, ${c.blocks_ns.filter((b) => b !== c.main_block_ns).join(" and ")} ns.`);
  parts.push(`Residues on the best path in at least ${100 * c.test_min_share}% of frames of either run were compared by their share of frames, with two-sided bootstrap p-values ` +
    `Holm-corrected over the ${D.occupancy.length} residues${D.has_distance ? `; the identity of each frame's worst step was compared the same way (${D.worst.length} steps)` : ""}.`);
  if (D.has_distance) {
    parts.push(`The effect at equal donor–acceptor distance is the group coefficient of an ordinary least-squares fit of log₁₀ T_DA on distance with a common slope across both runs. ` +
      `Per-step decay factors were recomputed from stored coordinates with the run parameters and reproduce the plugin's T_DA to within ` +
      `${Math.max(A.max_step_error, B.max_step_error).toExponential(0)} in log₁₀ in every frame.`);
  }
  parts.push(`Integrated autocorrelation times used Sokal's automatic window (c = ${c.sokal_c}). Intervals reflect sampling within each trajectory, not variation between replicas.`);
  return parts.join(" ");
}

function renderMethods() {
  $("methods").textContent = methodsText();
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
  const fields = [
    ["run directory", (r) => esc(r.dir)],
    ["trajectory", (r) => r.details.trajectory ? `<code>${esc(r.details.trajectory.path || "")}</code>` : "–"],
    ["frames in trajectory", (r) => r.n_frames],
    ["topology sha256", (r) => r.details.prmtop && r.details.prmtop.sha256 ? `<code>${esc(r.details.prmtop.sha256.slice(0, 16))}…</code>` : "–"],
    ["plugin", (r) => esc(r.details.plugin || "–")],
    ["VMD", (r) => esc(vmdVersion(r.details.vmd).trim() || "–")],
    ["started", (r) => esc(r.details.started_at || "–")],
    ["written", (r) => esc(r.details.written_at || "–")],
    ["largest step-cost mismatch", (r) => r.max_step_error == null ? "–" : r.max_step_error.toExponential(1)],
    ["residue aliases", (r) => esc(Object.entries(r.aliases || {}).map(([k, v]) => `${k}=${v}`).join(", ") || "none")],
  ];
  $("prov").innerHTML = `<table class="t"><tr><th></th><th>${keyDot(0)}${NA}</th><th>${keyDot(1)}${NB}</th></tr>` +
    fields.map(([label, f]) => `<tr><td>${label}</td><td>${f(A)}</td><td>${f(B)}</td></tr>`).join("") + "</table>";
  $("params").innerHTML = `<table class="t">` + Object.entries(A.params).map(([k, v]) => `<tr><td><code>${esc(k)}</code></td><td>${esc(v)}</td></tr>`).join("") + "</table>";
}

// ------------------------------------------------------------------ start

function renderAll() {
  renderForest(); renderHist(); renderOcc(); renderScatter(); renderTrust();
}
renderHeader();
renderAnswers();
renderNecks();
renderMethods();
renderAll();
let resizeTimer = null;
let lastW = window.innerWidth;
window.addEventListener("resize", () => {
  if (window.innerWidth === lastW) return;
  lastW = window.innerWidth;
  clearTimeout(resizeTimer);
  resizeTimer = setTimeout(renderAll, 150);
});
