// Shared engine for the FE courses. Small, readable versions of the textbook methods.
// Every lab calls these functions live, and checks/test_fe.js compares them with an independent Python version.

// ---------- Dense linear algebra, for the small labs ----------
// Gaussian elimination with partial pivoting. A pivot below 1e-10 of the largest entry counts as singular.
function solveDense(A, b) {
  var n = b.length, M = A.map(function (r, i) { return r.slice().concat([b[i]]); }), big = 0, i, j, k;
  for (i = 0; i < n; i++) for (j = 0; j < n; j++) big = Math.max(big, Math.abs(A[i][j]));
  for (k = 0; k < n; k++) {
    var p = k;
    for (i = k + 1; i < n; i++) if (Math.abs(M[i][k]) > Math.abs(M[p][k])) p = i;
    if (Math.abs(M[p][k]) <= 1e-10 * big) return { ok: false, x: null };
    var t = M[k]; M[k] = M[p]; M[p] = t;
    for (i = k + 1; i < n; i++) { var f = M[i][k] / M[k][k]; if (f) for (j = k; j <= n; j++) M[i][j] -= f * M[k][j]; }
  }
  var x = new Array(n).fill(0);
  for (i = n - 1; i >= 0; i--) { var s = M[i][n]; for (j = i + 1; j < n; j++) s -= M[i][j] * x[j]; x[i] = s / M[i][i]; }
  return { ok: true, x: x };
}
// Eigenvalues and eigenvectors of a small symmetric matrix by Jacobi rotations, sorted from smallest.
function eigSym(A) {
  var n = A.length, a = A.map(function (r) { return r.slice(); }), v = [], i, j, k, it;
  for (i = 0; i < n; i++) { v.push(new Array(n).fill(0)); v[i][i] = 1; }
  for (it = 0; it < 100; it++) {
    var off = 0; for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) off += a[i][j] * a[i][j];
    if (off < 1e-24) break;
    for (var p = 0; p < n; p++) for (var q = p + 1; q < n; q++) {
      if (Math.abs(a[p][q]) < 1e-300) continue;
      var th = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = (th >= 0 ? 1 : -1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (k = 0; k < n; k++) { var akp = a[k][p], akq = a[k][q]; a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
      for (k = 0; k < n; k++) { var apk = a[p][k], aqk = a[q][k]; a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk; }
      for (k = 0; k < n; k++) { var vkp = v[k][p], vkq = v[k][q]; v[k][p] = c * vkp - s * vkq; v[k][q] = s * vkp + c * vkq; }
    }
  }
  var idx = []; for (i = 0; i < n; i++) idx.push(i);
  idx.sort(function (x, y) { return a[x][x] - a[y][y]; });
  return { values: idx.map(function (i) { return a[i][i]; }), vectors: idx.map(function (i) { return v.map(function (r) { return r[i]; }); }) };
}

// ---------- 1D bars ----------
// A bar fixed at x = 0 and split into n equal linear elements.
// EA(x) is the axial stiffness, q(x) the load per length, F a point load at the free end.
// The element stiffness uses the average EA, which is exact when EA varies linearly.
function bar1D(n, L, EA, q, F) {
  var h = L / n, K = [], f = new Array(n).fill(0), g = [-1 / Math.sqrt(3), 1 / Math.sqrt(3)], e, i, j;
  for (i = 0; i < n; i++) K.push(new Array(n).fill(0));
  for (e = 0; e < n; e++) {
    var x0 = e * h, k = (EA(x0) + EA(x0 + h)) / 2 / h, fe = [0, 0];
    g.forEach(function (s) { var x = x0 + (s + 1) / 2 * h, N2 = (s + 1) / 2; fe[0] += q(x) * (1 - N2) * h / 2; fe[1] += q(x) * N2 * h / 2; });
    var d = [e - 1, e];  // unknowns are nodes 1..n, stored at 0..n-1. Node 0 is fixed.
    for (i = 0; i < 2; i++) { if (d[i] < 0) continue; f[d[i]] += fe[i]; for (j = 0; j < 2; j++) if (d[j] >= 0) K[d[i]][d[j]] += (i === j ? 1 : -1) * k; }
  }
  f[n - 1] += F;
  var s = solveDense(K, f);
  return [0].concat(s.x);
}

// ---------- The 4-node quadrilateral (Q4) in plane stress ----------
var G2 = [-1 / Math.sqrt(3), 1 / Math.sqrt(3)];
function Dmat(E, nu) { var c = E / (1 - nu * nu); return [[c, c * nu, 0], [c * nu, c, 0], [0, 0, c * (1 - nu) / 2]]; }
function q4N(xi, eta) {
  return { N: [(1 - xi) * (1 - eta) / 4, (1 + xi) * (1 - eta) / 4, (1 + xi) * (1 + eta) / 4, (1 - xi) * (1 + eta) / 4],
    dxi: [-(1 - eta) / 4, (1 - eta) / 4, (1 + eta) / 4, -(1 + eta) / 4], deta: [-(1 - xi) / 4, -(1 + xi) / 4, (1 + xi) / 4, (1 - xi) / 4] };
}
// B links the 8 nodal displacements to the 3 strains (exx, eyy, gxy) at one point.
function q4B(xy, xi, eta) {
  var s = q4N(xi, eta), J = [[0, 0], [0, 0]], a;
  for (a = 0; a < 4; a++) { J[0][0] += s.dxi[a] * xy[a][0]; J[0][1] += s.dxi[a] * xy[a][1]; J[1][0] += s.deta[a] * xy[a][0]; J[1][1] += s.deta[a] * xy[a][1]; }
  var det = J[0][0] * J[1][1] - J[0][1] * J[1][0], B = [new Array(8).fill(0), new Array(8).fill(0), new Array(8).fill(0)];
  for (a = 0; a < 4; a++) {
    var dx = (J[1][1] * s.dxi[a] - J[0][1] * s.deta[a]) / det, dy = (-J[1][0] * s.dxi[a] + J[0][0] * s.deta[a]) / det;
    B[0][2 * a] = dx; B[1][2 * a + 1] = dy; B[2][2 * a] = dy; B[2][2 * a + 1] = dx;
  }
  return { B: B, det: det, N: s.N };
}
function addBtDB(K, B, D, w) {
  for (var i = 0; i < 8; i++) for (var j = 0; j < 8; j++) {
    var s = 0; for (var p = 0; p < 3; p++) { if (!B[p][i]) continue; for (var q = 0; q < 3; q++) s += B[p][i] * D[p][q] * B[q][j]; }
    K[i][j] += s * w;
  }
}
// rule: "full" uses 2 x 2 Gauss points, "reduced" uses 1 point, "selective" uses 2 x 2 for stretching and 1 point for shear.
function q4K(xy, E, nu, rule) {
  var D = Dmat(E, nu), K = [], i;
  for (i = 0; i < 8; i++) K.push(new Array(8).fill(0));
  var Dn = [[D[0][0], D[0][1], 0], [D[1][0], D[1][1], 0], [0, 0, 0]], Ds = [[0, 0, 0], [0, 0, 0], [0, 0, D[2][2]]];
  if (rule === "reduced") { var b0 = q4B(xy, 0, 0); addBtDB(K, b0.B, D, 4 * b0.det); return K; }
  G2.forEach(function (xi) { G2.forEach(function (eta) { var b = q4B(xy, xi, eta); addBtDB(K, b.B, rule === "selective" ? Dn : D, b.det); }); });
  if (rule === "selective") { var c = q4B(xy, 0, 0); addBtDB(K, c.B, Ds, 4 * c.det); }
  return K;
}

// ---------- Structured grids of identical rectangular Q4 elements ----------
// act(i, j) gives each element a stiffness factor: 0 means empty. Used for beams, brackets and bone images.
function Grid(nx, ny, dx, dy, act, E, nu, rule) {
  this.nx = nx; this.ny = ny; this.dx = dx; this.dy = dy; this.E = E; this.nu = nu;
  this.Ke = q4K([[0, 0], [dx, 0], [dx, dy], [0, dy]], E, nu, rule || "full");
  this.colMajor = nx >= ny;  // number nodes across the short side first, so the matrix stays narrow
  this.elems = [];
  for (var j = 0; j < ny; j++) for (var i = 0; i < nx; i++) { var s = act(i, j); if (s > 0) this.elems.push([i, j, s]); }
  this.used = new Uint8Array((nx + 1) * (ny + 1));
  var self = this;
  this.elems.forEach(function (e) { self.nodesOf(e).forEach(function (n) { self.used[n] = 1; }); });
}
Grid.prototype.node = function (i, j) { return this.colMajor ? i * (this.ny + 1) + j : j * (this.nx + 1) + i; };
Grid.prototype.xy = function (n) { var i, j; if (this.colMajor) { i = Math.floor(n / (this.ny + 1)); j = n % (this.ny + 1); } else { j = Math.floor(n / (this.nx + 1)); i = n % (this.nx + 1); } return [i * this.dx, j * this.dy, i, j]; };
Grid.prototype.nodesOf = function (e) { var i = e[0], j = e[1]; return [this.node(i, j), this.node(i + 1, j), this.node(i + 1, j + 1), this.node(i, j + 1)]; };
Grid.prototype.dofsOf = function (e) { var d = []; this.nodesOf(e).forEach(function (n) { d.push(2 * n, 2 * n + 1); }); return d; };
// fixed and loads are objects {dof: value}. Returns {ok, u, reactions}. Uses a banded Cholesky solve.
Grid.prototype.solve = function (fixed, loads) {
  var nd = 2 * (this.nx + 1) * (this.ny + 1), map = new Int32Array(nd).fill(-1), N = 0, d, self = this;
  for (d = 0; d < nd; d++) if (this.used[d >> 1] && !(d in fixed)) map[d] = N++;
  var bw = 0;
  this.elems.forEach(function (e) { var ds = self.dofsOf(e).map(function (x) { return map[x]; }).filter(function (x) { return x >= 0; }); if (ds.length) bw = Math.max(bw, Math.max.apply(null, ds) - Math.min.apply(null, ds)); });
  var W = bw + 1, A = new Float64Array(N * W), rhs = new Float64Array(N), Ke = this.Ke;
  for (d in loads) if (map[d] >= 0) rhs[map[d]] += loads[d];
  this.elems.forEach(function (e) {
    var ds = self.dofsOf(e), s = e[2];
    for (var a = 0; a < 8; a++) {
      var ra = map[ds[a]]; if (ra < 0) continue;
      for (var b = 0; b < 8; b++) {
        var rb = map[ds[b]];
        if (rb < 0) { if (ds[b] in fixed) rhs[ra] -= s * Ke[a][b] * fixed[ds[b]]; }
        else if (ra >= rb) A[ra * W + (ra - rb)] += s * Ke[a][b];
      }
    }
  });
  var dmax = 0, i, j, k;
  for (i = 0; i < N; i++) dmax = Math.max(dmax, A[i * W]);
  for (i = 0; i < N; i++) {
    for (j = Math.max(0, i - bw); j <= i; j++) {
      var sum = A[i * W + (i - j)], k0 = Math.max(0, i - bw);
      for (k = k0; k < j; k++) sum -= A[i * W + (i - k)] * A[j * W + (j - k)];
      if (i === j) { if (sum <= 1e-9 * dmax) return { ok: false }; A[i * W] = Math.sqrt(sum); }
      else A[i * W + (i - j)] = sum / A[j * W];
    }
  }
  var y = new Float64Array(N);
  for (i = 0; i < N; i++) { var s1 = rhs[i]; for (k = Math.max(0, i - bw); k < i; k++) s1 -= A[i * W + (i - k)] * y[k]; y[i] = s1 / A[i * W]; }
  for (i = N - 1; i >= 0; i--) { var s2 = y[i]; for (k = i + 1; k <= Math.min(N - 1, i + bw); k++) s2 -= A[k * W + (k - i)] * y[k]; y[i] = s2 / A[i * W]; }
  var u = new Float64Array(nd);
  for (d = 0; d < nd; d++) u[d] = map[d] >= 0 ? y[map[d]] : (d in fixed ? fixed[d] : 0);
  return { ok: true, u: u, n: N, band: W, reactions: this.mul(u) };
};
// K times u, one element at a time. Real micro-FE solvers work like this and never store the big matrix.
Grid.prototype.mul = function (u) {
  var r = new Float64Array(u.length), Ke = this.Ke, self = this;
  this.elems.forEach(function (e) {
    var ds = self.dofsOf(e), s = e[2];
    for (var a = 0; a < 8; a++) { var t = 0; for (var b = 0; b < 8; b++) t += Ke[a][b] * u[ds[b]]; r[ds[a]] += s * t; }
  });
  return r;
};
// Conjugate gradients with a Jacobi preconditioner, matrix free. Returns the residual history too.
Grid.prototype.pcg = function (fixed, loads, tol, maxit) {
  var nd = 2 * (this.nx + 1) * (this.ny + 1), free = new Uint8Array(nd), dg = new Float64Array(nd), Ke = this.Ke, self = this, d;
  for (d = 0; d < nd; d++) free[d] = this.used[d >> 1] && !(d in fixed) ? 1 : 0;
  this.elems.forEach(function (e) { self.dofsOf(e).forEach(function (x, a) { dg[x] += e[2] * Ke[a][a]; }); });
  var u = new Float64Array(nd); for (d in fixed) u[d] = fixed[d];
  var r = this.mul(u); for (d = 0; d < nd; d++) r[d] = free[d] ? (loads[d] || 0) - r[d] : 0;
  var z = new Float64Array(nd), p = new Float64Array(nd), rz = 0, r0 = 0, hist = [];
  for (d = 0; d < nd; d++) { z[d] = free[d] ? r[d] / dg[d] : 0; p[d] = z[d]; rz += r[d] * z[d]; r0 += r[d] * r[d]; }
  r0 = Math.sqrt(r0); hist.push(1);
  for (var it = 1; it <= (maxit || 5000); it++) {
    var q = this.mul(p), pq = 0; for (d = 0; d < nd; d++) { if (!free[d]) q[d] = 0; pq += p[d] * q[d]; }
    var al = rz / pq, rr = 0, rz2 = 0;
    for (d = 0; d < nd; d++) { u[d] += al * p[d]; r[d] -= al * q[d]; rr += r[d] * r[d]; }
    hist.push(Math.sqrt(rr) / r0);
    if (Math.sqrt(rr) / r0 < (tol || 1e-8)) return { ok: true, u: u, iters: it, hist: hist };
    for (d = 0; d < nd; d++) { z[d] = free[d] ? r[d] / dg[d] : 0; rz2 += r[d] * z[d]; }
    var be = rz2 / rz; rz = rz2;
    for (d = 0; d < nd; d++) p[d] = z[d] + be * p[d];
  }
  return { ok: false, u: u, iters: maxit, hist: hist };
};
// Stress at the element centre: [sxx, syy, sxy, von Mises, strain energy density].
Grid.prototype.stress = function (u, e) {
  var b = q4B([[0, 0], [this.dx, 0], [this.dx, this.dy], [0, this.dy]], 0, 0).B, ds = this.dofsOf(e), eps = [0, 0, 0], D = Dmat(this.E * e[2], this.nu), sig = [0, 0, 0], p, q;
  for (p = 0; p < 3; p++) for (q = 0; q < 8; q++) eps[p] += b[p][q] * u[ds[q]];
  for (p = 0; p < 3; p++) for (q = 0; q < 3; q++) sig[p] += D[p][q] * eps[q];
  var vm = Math.sqrt(sig[0] * sig[0] - sig[0] * sig[1] + sig[1] * sig[1] + 3 * sig[2] * sig[2]);
  return [sig[0], sig[1], sig[2], vm, (sig[0] * eps[0] + sig[1] * eps[1] + sig[2] * eps[2]) / 2];
};

// Von Mises stress at any point (x, y), found from the element that contains it.
Grid.prototype.stressAt = function (u, x, y) {
  var i = Math.min(this.nx - 1, Math.floor(x / this.dx)), j = Math.min(this.ny - 1, Math.floor(y / this.dy)), e = null;
  for (var k = 0; k < this.elems.length; k++) if (this.elems[k][0] === i && this.elems[k][1] === j) e = this.elems[k];
  if (!e) return NaN;
  var xi = 2 * (x / this.dx - i) - 1, eta = 2 * (y / this.dy - j) - 1, b = q4B([[0, 0], [this.dx, 0], [this.dx, this.dy], [0, this.dy]], xi, eta).B, ds = this.dofsOf(e), eps = [0, 0, 0], D = Dmat(this.E * e[2], this.nu), s = [0, 0, 0], p, q;
  for (p = 0; p < 3; p++) for (q = 0; q < 8; q++) eps[p] += b[p][q] * u[ds[q]];
  for (p = 0; p < 3; p++) for (q = 0; q < 3; q++) s[p] += D[p][q] * eps[q];
  return Math.sqrt(s[0] * s[0] - s[0] * s[1] + s[1] * s[1] + 3 * s[2] * s[2]);
};

// ---------- A made-up 2D slice of trabecular bone ----------
// The struts are the walls between random cells (a Voronoi pattern), which always form one connected network.
// Each pixel stores its distance to the nearest wall and which wall that is, so walls can be thinned or removed.
function boneField(n, seed) {
  var s = seed || 11, rnd = function () { s = (s * 16807) % 2147483647; return s / 2147483647; }, pts = [], sx = 11, sy = 13, i, j, x, y;
  for (j = -1; j * sy < n + sy; j++) for (i = -1; i * sx < n + sx; i++) pts.push([(i + .2 + .6 * rnd()) * sx, (j + .2 + .6 * rnd()) * sy]);
  var dist = new Float64Array(n * n), wall = new Int32Array(n * n);
  for (y = 0; y < n; y++) for (x = 0; x < n; x++) {
    var px = x + .5, py = y + .5, b1 = -1, b2 = -1, d1 = 1e9, d2 = 1e9;
    for (i = 0; i < pts.length; i++) { var dx = pts[i][0] - px, dy = pts[i][1] - py, d = dx * dx + dy * dy; if (d < d1) { d2 = d1; b2 = b1; d1 = d; b1 = i; } else if (d < d2) { d2 = d; b2 = i; } }
    var sep = Math.hypot(pts[b1][0] - pts[b2][0], pts[b1][1] - pts[b2][1]);
    dist[y * n + x] = (d2 - d1) / (2 * sep); wall[y * n + x] = Math.min(b1, b2) * 4096 + Math.max(b1, b2);
  }
  return { dist: dist, wall: wall };
}
// Bone = pixels closer than thick / 2 to a wall that has not been removed. perf is the share of walls removed.
// Then keep only bone connected to both the top and bottom rows. Loose pieces would float away and make K singular.
function boneMask(field, n, thick, perf, holes) {
  var m = new Uint8Array(n * n), cand = new Uint8Array(n * n), i;
  for (i = 0; i < n * n; i++) {
    var w = field.wall[i], h = ((w * 2654435761) >>> 0) % 1000 / 1000;
    cand[i] = field.dist[i] < thick / 2 && h >= (perf || 0) ? 1 : 0;
    m[i] = cand[i] && !(holes && holes[i]) ? 1 : 0;
  }
  function fill(row) {
    var seen = new Uint8Array(n * n), st = [];
    for (var x = 0; x < n; x++) if (m[row * n + x]) { seen[row * n + x] = 1; st.push(row * n + x); }
    while (st.length) { var p = st.pop(), px = p % n, py = (p - px) / n; [[1, 0], [-1, 0], [0, 1], [0, -1]].forEach(function (d) { var X = px + d[0], Y = py + d[1], q = Y * n + X; if (X >= 0 && Y >= 0 && X < n && Y < n && m[q] && !seen[q]) { seen[q] = 1; st.push(q); } }); }
    return seen;
  }
  var a = fill(0), b = fill(n - 1), keep = new Uint8Array(n * n), loose = 0;
  for (i = 0; i < n * n; i++) { keep[i] = m[i] && a[i] && b[i] ? 1 : 0; if (m[i] && !keep[i]) loose++; }
  return { mask: keep, loose: loose, cand: cand };
}
// Squeeze the slice by strain eps between two plates. Returns the apparent modulus and the solution.
// Bottom plate: no vertical movement, one node also held sideways. Top plate: moved down, free to slide.
function compressSlice(mask, n, Et, nu, eps, usePCG) {
  var g = new Grid(n, n, 1, 1, function (i, j) { return mask[(n - 1 - j) * n + i] ? 1 : 0; }, Et, nu, "full"), fx = {}, side = false, i;
  for (i = 0; i <= n; i++) {
    var b = g.node(i, 0), t = g.node(i, n);
    if (g.used[b]) { fx[2 * b + 1] = 0; if (!side) { fx[2 * b] = 0; side = true; } }
    if (g.used[t]) fx[2 * t + 1] = -eps * n;
  }
  var s = usePCG ? g.pcg(fx, {}, 1e-9, 20000) : g.solve(fx, {});
  if (!s.ok && !usePCG) return { ok: false };
  var r = usePCG ? g.mul(s.u) : s.reactions, F = 0;
  for (i = 0; i <= n; i++) { var t2 = g.node(i, n); if (g.used[t2]) F -= r[2 * t2 + 1]; }
  return { ok: true, Eapp: F / n / eps, g: g, u: s.u, iters: s.iters, hist: s.hist };
}

// The slackline: two straight halves of length L with axial stiffness EA and no pre-tension. Load P at the middle, sag w.
function slack(L, EA) {
  function P(w) { var l = Math.sqrt(L * L + w * w); return 2 * EA * (l - L) / L * w / l; }
  function K(w) { var e = 1e-7; return (P(w + e) - P(w - e)) / (2 * e); }
  function sag(F) { var lo = 0, hi = L; for (var i = 0; i < 200; i++) { var m = (lo + hi) / 2; if (P(m) < F) lo = m; else hi = m; } return (lo + hi) / 2; }
  return { P: P, K: K, sag: sag };
}
// A made-up foam block in compression: elastic rise, a plateau while cells buckle, then densification as cells close up.
// Strain e must stay below ed (fully squashed). Stress in MPa.
var FOAM = { E: 20, sp: 1, B: 0.05, ed: 0.8 };
FOAM.f = function (e) { return FOAM.sp * Math.tanh(FOAM.E * e / FOAM.sp) + FOAM.B * Math.pow(e / (FOAM.ed - e), 2); };
FOAM.k = function (e) { var c = Math.cosh(FOAM.E * e / FOAM.sp); return FOAM.E / (c * c) + FOAM.B * 2 * (e / (FOAM.ed - e)) * (FOAM.ed / Math.pow(FOAM.ed - e, 2)); };
// Newton for one load level, as real solvers do it: stop at mx iterations, or as soon as a guess is impossible.
FOAM.newton = function (F, e, mx) {
  var path = [e];
  for (var i = 1; i <= (mx || 10); i++) {
    var e2 = e + (F - FOAM.f(e)) / FOAM.k(e); path.push(e2);
    if (!(e2 >= 0 && e2 < FOAM.ed)) return { ok: false, its: i, path: path, why: "impossible" };
    e = e2;
    if (Math.abs(F - FOAM.f(e)) < 1e-6 * F) return { ok: true, its: i, path: path, e: e };
  }
  return { ok: false, its: mx || 10, path: path, why: "slow" };
};
// Automatic load stepping: try a step, halve it after a failure, grow it by 1.5 after an easy success (4 iterations or fewer).
FOAM.auto = function (Ftot, d0, mx) {
  var lam = 0, d = d0 || 1, e = 0, log = [];
  while (lam < 1 - 1e-12 && log.length < 60) {
    d = Math.min(d, 1 - lam);
    var r = FOAM.newton(Ftot * (lam + d), e, mx || 10);
    if (!r.ok) { log.push({ ok: false, at: lam + d, its: r.its, why: r.why, from: lam }); d /= 2; continue; }
    lam += d; e = r.e; log.push({ ok: true, at: lam, its: r.its, e: e });
    if (r.its <= 4) d *= 1.5;
  }
  return log;
};
// Penalty contact in 1D: a spring k pushes a block toward a wall at gap g0 with force F. kp is the penalty spring.
function contact1D(k, g0, F, kp) {
  var u = F / k;
  if (u <= g0) return { u: u, pen: 0, Fc: 0 };
  u = (F + kp * g0) / (k + kp);
  return { u: u, pen: u - g0, Fc: kp * (u - g0) };
}
// Augmented Lagrangian: keep the penalty, but add a pressure lam that is updated from the penetration each round.
function augLag(k, g0, F, kp, rounds) {
  var lam = 0, out = [];
  for (var i = 0; i < rounds; i++) {
    var u = F / k;
    if (u > g0) u = (F + kp * g0 - lam) / (k + kp);
    var pen = Math.max(0, u - g0); out.push({ pen: pen, lam: lam }); lam += kp * pen;
  }
  return out;
}

// ---------- Nonlinear helpers ----------
// Newton-Raphson on one unknown. fint(u) is the internal force, kt(u) the tangent. modified = true keeps the first tangent.
function newton1(fint, kt, F, u0, opt) {
  opt = opt || {}; var u = u0, path = [], K0 = kt(u0), tol = opt.tol || 1e-10, max = opt.max || 30;
  for (var k = 0; k <= max; k++) {
    var R = F - fint(u); path.push({ k: k, u: u, R: R });
    if (Math.abs(R) <= tol * Math.max(1, Math.abs(F))) return { ok: true, u: u, path: path };
    var K = opt.modified ? K0 : kt(u);
    if (!isFinite(u) || Math.abs(u) > 1e6 || K === 0) return { ok: false, u: u, path: path };
    u += R / K;
  }
  return { ok: false, u: u, path: path };
}
// The two-bar arch (von Mises truss): half-span a, rise h, axial stiffness EA. Load P down, deflection w down.
function arch(a, h, EA) {
  var L0 = Math.sqrt(a * a + h * h);
  function P(w) { var l = Math.sqrt(a * a + (h - w) * (h - w)); return 2 * EA * (L0 - l) / L0 * (h - w) / l; }
  function K(w) { var e = 1e-6; return (P(w + e) - P(w - e)) / (2 * e); }
  return { P: P, K: K, L0: L0 };
}
// One step of 1D elastoplasticity with linear isotropic hardening (return mapping).
// state = {ep, alpha}. Returns stress, the trial stress, the new state and the tangent.
function plastic1D(eps, state, E, sy, H) {
  var tr = E * (eps - state.ep), f = Math.abs(tr) - (sy + H * state.alpha);
  if (f <= 0) return { s: tr, trial: tr, st: { ep: state.ep, alpha: state.alpha }, Et: E, yielded: false };
  var dg = f / (E + H), sg = tr > 0 ? 1 : -1;
  return { s: tr - E * dg * sg, trial: tr, st: { ep: state.ep + dg * sg, alpha: state.alpha + dg }, Et: E * H / (E + H), yielded: true };
}

if (typeof module !== "undefined") module.exports = { slack: slack, FOAM: FOAM, contact1D: contact1D, augLag: augLag, boneField: boneField, boneMask: boneMask, compressSlice: compressSlice, solveDense: solveDense, eigSym: eigSym, bar1D: bar1D, Dmat: Dmat, q4N: q4N, q4B: q4B, q4K: q4K, Grid: Grid, newton1: newton1, arch: arch, plastic1D: plastic1D };
