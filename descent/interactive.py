"""Build interactive/index.html: one self-contained page (data and code inlined, no network requests).

The page shows, for a chosen case (nominal or a saved Monte Carlo trial), the
trajectories (downrange vs altitude) and throttle histories of each method side
by side, with a time slider and a table of each method's state at that time.
"""

import json

from descent.comparison import LABELS
from descent.reporting import STYLE

FIELDS = ("t_s", "downrange_m", "altitude_m", "v_horizontal_mps", "v_up_mps", "throttle", "mass_kg")

_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Apollo-style vs convex descent guidance: trajectory viewer</title>
<style>
body { font-family: Georgia, "Times New Roman", serif; color: #111; background: #fff; margin: 1.5em auto; max-width: 1100px; padding: 0 1em; line-height: 1.4; }
h1 { font-size: 1.4em; margin-bottom: 0.2em; }
p.note { font-size: 0.9em; color: #333; }
.controls { margin: 0.8em 0; font-size: 0.95em; }
.controls label { margin-right: 1.2em; }
.plots { display: flex; gap: 12px; flex-wrap: wrap; }
.plots figure { margin: 0; flex: 1 1 520px; }
figcaption { font-size: 0.85em; color: #333; }
canvas { border: 1px solid #999; width: 100%; height: auto; }
table { border-collapse: collapse; font-size: 0.9em; margin-top: 0.8em; }
th, td { border: 1px solid #999; padding: 2px 8px; text-align: right; }
th:first-child, td:first-child { text-align: left; }
input[type=range] { width: 60%; vertical-align: middle; }
.swatch { display: inline-block; width: 18px; height: 0; border-top-width: 3px; vertical-align: middle; margin-right: 4px; }
</style>
</head>
<body>
<h1>Apollo-style vs convex powered-descent guidance: trajectory viewer</h1>
<p class="note">Simulated closed-loop descents from powered-descent initiation (PDI) to touchdown on a
spherical, rotating Moon (3-DOF point mass). The Apollo-style law is a <em>reconstruction</em> with
designed targets, not the flight software; all vehicle and scenario numbers are UNVERIFIED placeholders.
See <code>report/index.md</code> for methods, conditions and limitations. Generated __GENERATED__ from
commit __GIT__.</p>
<div class="controls">
<label>Case: <select id="case"></select></label>
<label><input type="checkbox" id="zoom" checked> Trajectory: last 12 km only</label>
<span id="methods"></span>
</div>
<p class="note" id="casedesc"></p>
<div class="controls">
<label>Time since PDI: <input type="range" id="time" min="0" max="1000" step="1" value="0"> <span id="tlabel"></span></label>
</div>
<div class="plots">
<figure><canvas id="traj" width="1040" height="640"></canvas>
<figcaption>Downrange (surface arc from the site, km) vs altitude (m). Markers: state at the selected time.</figcaption></figure>
<figure><canvas id="thr" width="1040" height="640"></canvas>
<figcaption>Throttle setting (fraction of max thrust) vs time. Dashed: min throttle and max thrust; grey: 65-92.5 % band the Apollo procedures avoided.</figcaption></figure>
</div>
<table id="state"></table>
<script>
const DATA = __DATA__;
const STYLE = __STYLE__;
const LABELS = __LABELS__;
const BAND = __BAND__, MIN_THR = __MINTHR__;

const caseSel = document.getElementById("case"), zoomBox = document.getElementById("zoom");
const slider = document.getElementById("time"), tlabel = document.getElementById("tlabel");
const shown = {};
DATA.forEach((c, i) => { const o = document.createElement("option"); o.value = i; o.textContent = c.label; caseSel.appendChild(o); });
const methodSpan = document.getElementById("methods");
Object.keys(STYLE).forEach(m => {
  shown[m] = true;
  const l = document.createElement("label");
  l.innerHTML = `<input type="checkbox" checked data-m="${m}"> <span class="swatch" style="border-top: 3px ${STYLE[m].ls === "-" ? "solid" : (STYLE[m].ls === "--" ? "dashed" : "dotted")} ${STYLE[m].color}"></span>${LABELS[m]}`;
  methodSpan.appendChild(l);
});
methodSpan.addEventListener("change", e => { shown[e.target.dataset.m] = e.target.checked; draw(); });

function current() { return DATA[+caseSel.value]; }
function runs() { const c = current(); return Object.keys(c.runs).filter(m => shown[m]).map(m => [m, c.runs[m]]); }

// Value of field f at time t (linear interpolation; holds the last value after touchdown).
function at(run, f, t) {
  const ts = run.t_s, ys = run[f];
  if (t >= ts[ts.length - 1]) return ys[ys.length - 1];
  let lo = 0, hi = ts.length - 1;
  while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (ts[mid] <= t) lo = mid; else hi = mid; }
  if (f === "throttle") return ys[lo];               // zero-order hold between guidance updates
  const w = (t - ts[lo]) / (ts[hi] - ts[lo]);
  return ys[lo] + w * (ys[hi] - ys[lo]);
}

function niceTicks(lo, hi, n) {
  const span = hi - lo, raw = span / n, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 5, 10].map(k => k * mag).find(s => span / s <= n) || 10 * mag;
  const out = []; for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10));
  return out;
}

function axes(ctx, box, xr, yr, xlabel, ylabel) {
  const [L, T, W, H] = box;
  ctx.clearRect(0, 0, ctx.canvas.width, ctx.canvas.height);
  ctx.font = "22px Georgia"; ctx.fillStyle = "#111"; ctx.strokeStyle = "#ddd"; ctx.lineWidth = 1;
  const X = x => L + (x - xr[0]) / (xr[1] - xr[0]) * W, Y = y => T + H - (y - yr[0]) / (yr[1] - yr[0]) * H;
  ctx.textAlign = "center";
  niceTicks(xr[0], xr[1], 8).forEach(v => { ctx.beginPath(); ctx.moveTo(X(v), T); ctx.lineTo(X(v), T + H); ctx.stroke(); ctx.fillText(v, X(v), T + H + 26); });
  ctx.textAlign = "right";
  niceTicks(yr[0], yr[1], 6).forEach(v => { ctx.beginPath(); ctx.moveTo(L, Y(v)); ctx.lineTo(L + W, Y(v)); ctx.stroke(); ctx.fillText(v, L - 8, Y(v) + 7); });
  ctx.strokeStyle = "#111"; ctx.strokeRect(L, T, W, H);
  ctx.textAlign = "center"; ctx.fillText(xlabel, L + W / 2, T + H + 58);
  ctx.save(); ctx.translate(24, T + H / 2); ctx.rotate(-Math.PI / 2); ctx.fillText(ylabel, 0, 0); ctx.restore();
  return [X, Y];
}

function dash(ls) { return ls === "--" ? [14, 8] : (ls === ":" ? [3, 6] : []); }

function polyline(ctx, X, Y, xs, ys, style, box) {
  const [L, T, W, H] = box;
  ctx.save(); ctx.beginPath(); ctx.rect(L, T, W, H); ctx.clip();
  ctx.strokeStyle = style.color; ctx.lineWidth = 3; ctx.setLineDash(dash(style.ls)); ctx.beginPath();
  xs.forEach((x, i) => { if (i === 0) ctx.moveTo(X(x), Y(ys[i])); else ctx.lineTo(X(x), Y(ys[i])); });
  ctx.stroke(); ctx.restore();
}

function marker(ctx, x, y, color) {
  ctx.setLineDash([]); ctx.fillStyle = color; ctx.strokeStyle = "#fff"; ctx.lineWidth = 2;
  ctx.beginPath(); ctx.arc(x, y, 8, 0, 2 * Math.PI); ctx.fill(); ctx.stroke();
}

function drawTraj(t) {
  const ctx = document.getElementById("traj").getContext("2d"), box = [110, 20, 900, 520];
  const rs = runs(), zoom = zoomBox.checked;
  let xr, yr;
  if (zoom) { xr = [-12, 0.5]; yr = [0, 3500]; }
  else {
    const xs = rs.flatMap(([, r]) => r.downrange_m.map(v => v / 1e3)), ys = rs.flatMap(([, r]) => r.altitude_m);
    xr = [Math.min(...xs, -1), Math.max(...xs, 1)]; yr = [0, Math.max(...ys, 1) * 1.05];
  }
  const [X, Y] = axes(ctx, box, xr, yr, "Downrange from site (km)", "Altitude (m)");
  rs.forEach(([m, r]) => polyline(ctx, X, Y, r.downrange_m.map(v => v / 1e3), r.altitude_m, STYLE[m], box));
  rs.forEach(([m, r]) => {
    const x = at(r, "downrange_m", t) / 1e3, y = at(r, "altitude_m", t);
    if (x >= xr[0] && x <= xr[1] && y <= yr[1]) marker(ctx, X(x), Y(y), STYLE[m].color);
  });
}

function drawThr(t) {
  const ctx = document.getElementById("thr").getContext("2d"), box = [110, 20, 900, 520];
  const rs = runs(), tmax = Math.max(...rs.map(([, r]) => r.t_s[r.t_s.length - 1]), 1);
  const [X, Y] = axes(ctx, box, [0, tmax], [0, 1.1], "Time since PDI (s)", "Throttle (-)");
  if (BAND.length) { ctx.fillStyle = "rgba(160,160,160,0.3)"; ctx.fillRect(X(0), Y(BAND[1]), X(tmax) - X(0), Y(BAND[0]) - Y(BAND[1])); }
  [[1, [10, 6]], [MIN_THR, [10, 6]]].forEach(([v, d]) => { ctx.strokeStyle = "#111"; ctx.lineWidth = 1.5; ctx.setLineDash(d); ctx.beginPath(); ctx.moveTo(X(0), Y(v)); ctx.lineTo(X(tmax), Y(v)); ctx.stroke(); });
  rs.forEach(([m, r]) => {  // staircase: zero-order hold between updates
    const xs = [], ys = [];
    r.t_s.forEach((tt, i) => { if (i > 0) { xs.push(tt); ys.push(r.throttle[i - 1]); } xs.push(tt); ys.push(r.throttle[i]); });
    polyline(ctx, X, Y, xs, ys, STYLE[m], box);
  });
  ctx.setLineDash([4, 4]); ctx.strokeStyle = "#111"; ctx.lineWidth = 1.5;
  ctx.beginPath(); ctx.moveTo(X(t), box[1]); ctx.lineTo(X(t), box[1] + box[3]); ctx.stroke(); ctx.setLineDash([]);
}

function drawTable(t) {
  const rows = runs().map(([m, r]) => {
    const tf = r.t_s[r.t_s.length - 1], done = t >= tf;
    return `<tr><td>${LABELS[m]}</td><td>${(done ? tf : t).toFixed(0)}${done ? " (landed)" : ""}</td>` +
      `<td>${(at(r, "downrange_m", t) / 1e3).toFixed(2)}</td><td>${at(r, "altitude_m", t).toFixed(0)}</td>` +
      `<td>${at(r, "v_horizontal_mps", t).toFixed(1)}</td><td>${at(r, "v_up_mps", t).toFixed(1)}</td>` +
      `<td>${at(r, "throttle", t).toFixed(2)}</td><td>${at(r, "mass_kg", t).toFixed(0)}</td>` +
      `<td>${(r.mass_kg[0] - at(r, "mass_kg", t)).toFixed(0)}</td></tr>`;
  }).join("");
  document.getElementById("state").innerHTML = "<tr><th>Method</th><th>Time (s)</th><th>Downrange (km)</th><th>Altitude (m)</th>" +
    "<th>Horiz. speed (m/s)</th><th>Vert. velocity (m/s)</th><th>Throttle</th><th>Mass (kg)</th><th>Propellant used (kg)</th></tr>" + rows;
}

function draw() {
  const rs = runs(), tmax = Math.max(...rs.map(([, r]) => r.t_s[r.t_s.length - 1]), 1);
  slider.max = Math.ceil(tmax);
  const t = Math.min(+slider.value, tmax);
  tlabel.textContent = t.toFixed(0) + " s";
  document.getElementById("casedesc").textContent = current().description;
  drawTraj(t); drawThr(t); drawTable(t);
}
caseSel.addEventListener("change", draw); zoomBox.addEventListener("change", draw); slider.addEventListener("input", draw);
slider.value = 0; draw();
</script>
</body>
</html>
"""


def _subset(traj):
    """Keep only the fields the page uses; NaN-free (None replaced by 0 is never needed: fields are finite)."""
    return {k: traj[k] for k in FIELDS}


def build_html(cases, band, min_throttle, generated_at, git_hash):
    """Return the page as a string.

    cases: list of {"label", "description", "runs": {method: trajectory dict}}
        (trajectory dicts as written by descent.comparison.trajectory_record).
    band: [low, high] throttle band or []; min_throttle: fraction.
    """
    data = [{"label": c["label"], "description": c["description"],
             "runs": {m: _subset(t) for m, t in c["runs"].items()}} for c in cases]
    methods = [m for m in STYLE if any(m in c["runs"] for c in cases)]
    page = _TEMPLATE
    for key, value in (("__DATA__", json.dumps(data, separators=(",", ":"))),
                       ("__STYLE__", json.dumps({m: STYLE[m] for m in methods})),
                       ("__LABELS__", json.dumps({m: LABELS[m] for m in methods})),
                       ("__BAND__", json.dumps(list(band))), ("__MINTHR__", json.dumps(min_throttle)),
                       ("__GENERATED__", generated_at), ("__GIT__", git_hash)):
        page = page.replace(key, value)
    return page
