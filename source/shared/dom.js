// Small browser helpers shared by the lessons.
var $ = function (i) { return document.getElementById(i); };
function cssv(n) { return getComputedStyle(document.documentElement).getPropertyValue(n).trim(); }
var VIR = [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]];
function viridis(t) { t = Math.max(0, Math.min(.999, t)) * 4; var k = Math.floor(t), f = t - k; return [0, 1, 2].map(function (c) { return VIR[k][c] + (VIR[k + 1][c] - VIR[k][c]) * f; }); }
function rgb(c) { return "rgb(" + c.map(Math.round).join(",") + ")"; }
function fmt(v, d) { if (!isFinite(v)) return "∞"; return (v < 0 ? "−" : "") + Math.abs(v).toFixed(d === undefined ? 2 : d); }
function sci(v, d) { if (v === 0) return "0"; var e = Math.floor(Math.log10(Math.abs(v))); if (e > -3 && e < 4) return fmt(v, Math.max(0, (d || 2) - e)); return fmt(v / Math.pow(10, e), d || 2) + " × 10" + String(e).replace("-", "⁻").replace(/\d/g, function (c) { return "⁰¹²³⁴⁵⁶⁷⁸⁹"[+c]; }); }
function fitCanvas(c, h) { var r = window.devicePixelRatio || 1, w = c.clientWidth || 640; c.width = Math.round(w * r); c.height = Math.round(h * r); var x = c.getContext("2d"); x.setTransform(r, 0, 0, r, 0, 0); return { x: x, w: w, h: h }; }
// A line chart. Ticks can be numbers or [value, label]. Series: {d: [[x, y]], color, w, dash, dots}.
function plot(c, h, series, opt) {
  opt = opt || {}; var g = fitCanvas(c, h), x = g.x, L = opt.left || 50, R = 14, T = 12, B = opt.xlabel ? 46 : 30, W = g.w - L - R, H = h - T - B;
  var xs = opt.x || [0, 1], ys = opt.y || [0, 1], px = function (v) { return L + (v - xs[0]) / (xs[1] - xs[0]) * W; }, py = function (v) { return T + H - (v - ys[0]) / (ys[1] - ys[0]) * H; };
  x.clearRect(0, 0, g.w, h); x.strokeStyle = cssv("--line"); x.lineWidth = 1; x.strokeRect(L, T, W, H);
  x.fillStyle = cssv("--muted"); x.font = "12px " + cssv("--mono");
  function tk(t) { return Array.isArray(t) ? t : [t, String(t)]; }
  x.textAlign = "center"; (opt.xt || []).forEach(function (t) { t = tk(t); x.fillText(t[1], px(t[0]), T + H + 17); });
  x.textAlign = "right"; (opt.yt || []).forEach(function (t) { t = tk(t); x.fillText(t[1], L - 6, py(t[0]) + 4); });
  if (opt.zero !== false && ys[0] < 0 && ys[1] > 0) { x.strokeStyle = cssv("--line"); x.beginPath(); x.moveTo(L, py(0)); x.lineTo(L + W, py(0)); x.stroke(); }
  if (opt.xlabel) { x.textAlign = "center"; x.font = "600 13px " + cssv("--text"); x.fillText(opt.xlabel, L + W / 2, h - 8); }
  x.save(); x.beginPath(); x.rect(L, T, W, H); x.clip();
  series.forEach(function (s) {
    x.strokeStyle = s.color; x.lineWidth = s.w || 2.5; x.setLineDash(s.dash || []); x.beginPath();
    s.d.forEach(function (p, i) { var a = px(p[0]), b = py(p[1]); if (i && isFinite(b)) x.lineTo(a, b); else x.moveTo(a, b); }); x.stroke(); x.setLineDash([]);
    if (s.dots) { x.fillStyle = s.color; s.d.forEach(function (p) { x.beginPath(); x.arc(px(p[0]), py(p[1]), s.dots, 0, 7); x.fill(); }); }
  });
  (opt.dots || []).forEach(function (d) { x.fillStyle = d.color; x.beginPath(); x.arc(px(d.x), py(d.y), d.r || 6, 0, 7); x.fill(); if (d.ring) { x.strokeStyle = cssv("--panel"); x.lineWidth = 2; x.stroke(); } });
  x.restore();
  if (opt.legend) { x.font = "600 13px " + cssv("--text"); x.textAlign = "left"; var lx = L + 12, ly = T + 16; opt.legend.forEach(function (e) { var wd = 28 + x.measureText(e[1]).width + 20; if (lx + wd > L + W) { lx = L + 12; ly += 20; } x.strokeStyle = e[0]; x.lineWidth = 3.5; x.setLineDash(e[2] || []); x.beginPath(); x.moveTo(lx, ly); x.lineTo(lx + 22, ly); x.stroke(); x.setLineDash([]); x.fillStyle = cssv("--fg"); x.fillText(e[1], lx + 28, ly + 4); lx += wd; }); }
  return { x: x, px: px, py: py, L: L, T: T, W: W, H: H };
}
// Draw a Grid model, deformed by u times scale. color(e) returns a fill colour or null for plain.
function drawGrid(c, h, g, u, scale, color, opt) {
  opt = opt || {}; var G = fitCanvas(c, h), x = G.x, pad = opt.pad || 14, X0 = opt.box || [0, 0, g.nx * g.dx, g.ny * g.dy];
  var sx = (G.w - 2 * pad) / (X0[2] - X0[0]), sy = (h - 2 * pad) / (X0[3] - X0[1]), s = Math.min(sx, sy), ox = pad + ((G.w - 2 * pad) - s * (X0[2] - X0[0])) / 2, oy = h - pad - ((h - 2 * pad) - s * (X0[3] - X0[1])) / 2;
  function P(n) { var q = g.xy(n), ux = u ? u[2 * n] * scale : 0, uy = u ? u[2 * n + 1] * scale : 0; return [ox + (q[0] + ux - X0[0]) * s, oy - (q[1] + uy - X0[1]) * s]; }
  x.clearRect(0, 0, G.w, h);
  if (opt.ghost) { x.strokeStyle = cssv("--line"); x.lineWidth = 1; g.elems.forEach(function (e) { var ns = g.nodesOf(e); x.beginPath(); ns.forEach(function (n, i) { var q = g.xy(n), a = ox + (q[0] - X0[0]) * s, b = oy - (q[1] - X0[1]) * s; if (i) x.lineTo(a, b); else x.moveTo(a, b); }); x.closePath(); x.stroke(); }); }
  g.elems.forEach(function (e) {
    var ns = g.nodesOf(e); x.beginPath(); ns.forEach(function (n, i) { var p = P(n); if (i) x.lineTo(p[0], p[1]); else x.moveTo(p[0], p[1]); }); x.closePath();
    var col = color ? color(e) : null; x.fillStyle = col || cssv("--soft"); x.fill();
    if (opt.lines !== false) { x.strokeStyle = opt.lineColor || cssv("--blue"); x.lineWidth = opt.lw || 1; x.stroke(); }
  });
  return { x: x, P: P, s: s, ox: ox, oy: oy };
}
// A multiple-choice quiz. Q = [[question, [answers], index of right answer, explanation]].
function quiz(Q, boxId, scoreId) {
  var box = $(boxId), right = 0, seen = 0;
  Q.forEach(function (q, i) {
    var w = document.createElement("div"); w.className = "lab"; var h = document.createElement("h3"); h.textContent = (i + 1) + ". " + q[0]; w.appendChild(h); var res = document.createElement("p");
    q[1].forEach(function (a, k) {
      var b = document.createElement("button"); b.type = "button"; b.textContent = a;
      b.addEventListener("click", function () {
        if (w.dataset.done) return; w.dataset.done = 1; seen++;
        if (k === q[2]) { right++; b.className = "right"; res.textContent = "Yes! " + q[3]; } else { b.className = "wrong"; w.querySelectorAll("button")[q[2]].className = "right"; res.textContent = "Not quite. " + q[3]; }
        if (seen === Q.length) $(scoreId).textContent = "You scored " + right + " out of " + Q.length + ".";
      });
      w.appendChild(b);
    });
    w.appendChild(res); box.appendChild(w);
  });
}
function press(on, off) { on.setAttribute("aria-pressed", "true"); off.forEach(function (b) { if (b !== on) b.setAttribute("aria-pressed", "false"); }); }
