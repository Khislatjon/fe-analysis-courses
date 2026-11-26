// Compare the course engine (shared/fe.js) with the independent Python reference (ref_linear.json).
// Run: node test_fe.js
var F = require("../shared/fe.js"), R = require("./ref_linear.json"), bad = 0;
function check(name, a, b, tol) { var ok = Math.abs(a - b) <= (tol || 1e-9) * Math.max(1, Math.abs(b)); if (!ok) bad++; console.log((ok ? "ok   " : "FAIL ") + name, a, b); }

// Tapered bar
[1, 2, 3, 4, 6, 8, 16].forEach(function (n) { var u = F.bar1D(n, 1, function (x) { return 1 - 0.5 * x; }, function () { return 0; }, 1); check("taper n=" + n, u[n], R.taper_tip[n]); });
// Uniform load
var u = F.bar1D(4, 1, function () { return 1; }, function () { return 1; }, 0);
u.forEach(function (v, i) { check("uniform node " + i, v, R.uniform_nodes_exact[i]); });
// Element zero modes
["full", "reduced", "selective"].forEach(function (r) {
  var e = F.eigSym(F.q4K([[0, 0], [1, 0], [1, 1], [0, 1]], 1, 0.3, r)).values;
  e.forEach(function (v, i) { check("eig " + r + " " + i, v, R["eig_" + r][i], 1e-8); });
});
// Cantilever
function cant(nx, ny, rule) {
  var g = new F.Grid(nx, ny, 10 / nx, 1 / ny, function () { return 1; }, 1, 0.3, rule), fx = {}, ld = {}, j;
  for (j = 0; j <= ny; j++) { fx[2 * g.node(0, j)] = 0; fx[2 * g.node(0, j) + 1] = 0; ld[2 * g.node(nx, j) + 1] = -(j === 0 || j === ny ? 0.5 : 1) / ny; }
  var s = g.solve(fx, ld); if (!s.ok) return [null, false];
  var t = 0; for (j = 0; j <= ny; j++) t -= s.u[2 * g.node(nx, j) + 1];
  return [t / (ny + 1) / R.beam_theory, true];
}
Object.keys(R.cantilever_ratio).forEach(function (k) {
  var p = k.split("_"), m = p[1].split("x"), r = cant(+m[0], +m[1], p[0]), ref = R.cantilever_ratio[k];
  if (!ref[1]) { var ok = !r[1]; if (!ok) bad++; console.log((ok ? "ok   " : "FAIL ") + "cantilever " + k + " singular in both"); }
  else check("cantilever " + k, r[0], ref[0], 1e-7);
});
// L bracket
function lshape(n) {
  var N = 2 * n, h = 1 / n, g = new F.Grid(N, N, h, h, function (i, j) { return i >= n && j >= n ? 0 : 1; }, 1, 0.3, "full"), fx = {}, ld = {}, i, j;
  for (i = 0; i <= n; i++) { fx[2 * g.node(i, N)] = 0; fx[2 * g.node(i, N) + 1] = 0; }
  for (j = 0; j <= n; j++) ld[2 * g.node(N, j) + 1] = -(j === 0 || j === n ? 0.5 : 1) / n;
  var s = g.solve(fx, ld), tip = 0; for (j = 0; j <= n; j++) tip -= s.u[2 * g.node(N, j) + 1];
  var vm = function (a, b) { var e = g.elems.filter(function (q) { return q[0] === a && q[1] === b; })[0]; return e ? g.stress(s.u, e)[3] : 0; };
  return [tip / (n + 1), Math.max(vm(n - 1, n - 1), vm(n, n - 1), vm(n - 1, n)), g.stressAt(s.u, 1.5, 0.875), g, s];
}
[2, 4, 8, 16, 32].forEach(function (n) { var r = lshape(n), ref = R.lshape[n]; check("L tip n=" + n, r[0], ref[0], 1e-7); check("L corner n=" + n, r[1], ref[1], 1e-7); check("L far n=" + n, r[2], ref[2], 1e-7); });
// PCG agrees with the direct solver
var L8 = lshape(16), fx = {}, ld = {}, n = 16, N = 32, i, j;
for (i = 0; i <= n; i++) { fx[2 * L8[3].node(i, N)] = 0; fx[2 * L8[3].node(i, N) + 1] = 0; }
for (j = 0; j <= n; j++) ld[2 * L8[3].node(N, j) + 1] = -(j === 0 || j === n ? 0.5 : 1) / n;
var p = L8[3].pcg(fx, ld, 1e-10, 20000), md = 0; for (i = 0; i < p.u.length; i++) md = Math.max(md, Math.abs(p.u[i] - L8[4].u[i]));
check("PCG vs direct, max difference", md, 0, 1e-6); console.log("     PCG iterations", p.iters);
console.log(bad ? bad + " FAILED" : "All checks passed");
