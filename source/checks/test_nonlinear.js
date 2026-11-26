// Compare the nonlinear parts of shared/fe.js with ref_nonlinear.py. Run: node test_nonlinear.js
var F = require("../shared/fe.js"), R = require("./ref_nonlinear.json"), bad = 0;
function check(name, a, b, tol) { var ok = Math.abs(a - b) <= (tol || 1e-6) * Math.max(1, Math.abs(b)); if (!ok) bad++; console.log((ok ? "ok   " : "FAIL ") + name, a, b); }
var s = F.slack(2, 20000);
Object.keys(R.slack_sag).forEach(function (P) { check("slack sag P=" + P, s.sag(+P), R.slack_sag[P][0], 1e-9); });
check("slack tangent at 0", s.K(0), 0, 1e-6);
var soft = [function (u) { return 3 * Math.tanh(u); }, function (u) { return 3 / Math.pow(Math.cosh(u), 2); }];
var stiff = [function (u) { return u + u * u * u; }, function (u) { return 1 + 3 * u * u; }];
function its(fn, Fv, mod) { var r = F.newton1(fn[0], fn[1], Fv, 0, { modified: mod, tol: 1e-10, max: 60 }); return r.ok ? r.path.length - 1 : null; }
Object.keys(R.newton_soft).forEach(function (Fv) { var a = its(soft, +Fv), b = R.newton_soft[Fv]; if (a !== b) bad++; console.log((a === b ? "ok   " : "FAIL ") + "soft Newton F=" + Fv, a, b); });
Object.keys(R.newton_soft_modified).forEach(function (Fv) { var a = its(soft, +Fv, true), b = R.newton_soft_modified[Fv]; if (a !== b) bad++; console.log((a === b ? "ok   " : "FAIL ") + "soft modified F=" + Fv, a, b); });
Object.keys(R.newton_stiff).forEach(function (Fv) { var a = its(stiff, +Fv), b = R.newton_stiff[Fv]; if (a !== b) bad++; console.log((a === b ? "ok   " : "FAIL ") + "stiff Newton F=" + Fv, a, b); });
Object.keys(R.newton_stiff_modified).forEach(function (Fv) { var a = its(stiff, +Fv, true), b = R.newton_stiff_modified[Fv]; if (a !== b) bad++; console.log((a === b ? "ok   " : "FAIL ") + "stiff modified F=" + Fv, a, b); });
var r2 = F.newton1(soft[0], soft[1], 2, 0, { tol: 1e-10 }); r2.path.forEach(function (p, i) { check("soft F=2 residual " + i, Math.abs(p.R), R.newton_soft_F2_residuals[i], 1e-6); });
var A = F.arch(1, 0.25, 1000), best = [0, 0]; for (var w = 0; w <= 0.25; w += 1e-6) { var p = A.P(w); if (p > best[1]) best = [w, p]; }
check("arch limit w", best[0], R.arch_limit[0], 1e-4); check("arch limit P", best[1], R.arch_limit[1], 1e-8);
var plas = [], st = { ep: 0, alpha: 0 }; [0.015, 0, -0.015, 0].forEach(function (e, i) { var o = F.plastic1D(e, st, 15000, 120, 1500); st = o.st; check("plastic stress " + i, o.s, R.plastic[i][1], 1e-9); check("plastic ep " + i, st.ep, R.plastic[i][2], 1e-9); });
Object.keys(R.penalty_pen).forEach(function (kp) { check("penalty kp=" + kp, F.contact1D(1, 1, 3, +kp).pen, R.penalty_pen[kp], 1e-9); });
F.augLag(1, 1, 3, 10, 6).forEach(function (o, i) { check("aug lag round " + i, o.pen, R.auglag_pen_kp10[i], 1e-9); });
var log = F.FOAM.auto(3, 1, 10); console.log(JSON.stringify(log.map(function (l) { return [l.ok ? "ok" : "cut", +l.at.toFixed(4), l.its, l.e !== undefined ? +l.e.toFixed(4) : l.why]; })));
check("foam final strain", log[log.length - 1].e, 0.6907783524669087, 1e-6);
var full = F.FOAM.newton(3, 0, 10); check("foam full-step second guess", full.path[2], 8.458, 1e-3);
console.log(bad ? bad + " FAILED" : "All checks passed");
