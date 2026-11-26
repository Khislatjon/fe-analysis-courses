"""Independent Python reference for the nonlinear labs. Run: python3 ref_nonlinear.py > ref_nonlinear.json"""
import json, math
import numpy as np
from scipy.optimize import brentq
out = {}

# 1. Slackline (no pre-tension): two straight segments of length L, load P at the middle, sag w.
#    Vertical balance: P = 2 N w / l, N = EA (l - L) / L, l = sqrt(L^2 + w^2). Made-up line: L = 2 m, EA = 20 kN.
L, EA = 2.0, 20000.0
Pw = lambda w: 2 * EA * (math.hypot(L, w) - L) / L * w / math.hypot(L, w)
sag = {}
for P in [10, 50, 100, 200, 500]:
    sag[P] = [brentq(lambda w: Pw(w) - P, 1e-9, L), L * (P / EA) ** (1 / 3)]
out["slack_sag"] = sag
out["slack_tangent_at_0"] = (Pw(1e-6) - Pw(-1e-6)) / 2e-6

# Newton on the slackline at the full load of 100 N, starting from a tiny sag, versus 10 load steps
def kt(w, e=1e-7): return (Pw(w + e) - Pw(w - e)) / (2 * e)
def newton(P, w, tol=1e-8, mx=50):
    hist = []
    for k in range(mx + 1):
        R = P - Pw(w); hist.append((w, R))
        if abs(R) < tol * P: return w, k, hist, True
        w = w + R / kt(w)
    return w, mx, hist, False
w, its, hist, ok = newton(100.0, 0.01)
out["slack_full_step"] = {"iters": its, "first_guesses": [h[0] for h in hist[:4]], "ok": ok}
w = 0.01; steps = []
for i in range(1, 11):
    w, its, _, ok = newton(10.0 * i, w); steps.append(its)
out["slack_10_steps_iters"] = steps

# 2. Newton on one spring. Softening: fint = 3 tanh(u). Stiffening: fint = u + u^3.
def nw(f, k, F, u0=0.0, modified=False, tol=1e-10, mx=60):
    u = u0; K0 = k(u0); res = []
    for i in range(mx + 1):
        R = F - f(u); res.append(abs(R))
        if abs(R) <= tol * max(1, abs(F)): return i, res, u
        u += R / (K0 if modified else k(u))
        if not np.isfinite(u) or abs(u) > 1e6: return None, res, u
    return None, res, u
soft = (lambda u: 3 * math.tanh(u), lambda u: 3 / math.cosh(u) ** 2)
stiff = (lambda u: u + u ** 3, lambda u: 1 + 3 * u ** 2)
out["newton_soft"] = {F: nw(*soft, F)[0] for F in [1.0, 2.0, 2.5, 2.9, 3.2]}
out["newton_soft_modified"] = {F: nw(*soft, F, modified=True)[0] for F in [1.0, 2.0, 2.5]}
out["newton_stiff"] = {F: nw(*stiff, F)[0] for F in [1.0, 4.0, 10.0, 30.0]}
out["newton_stiff_modified"] = {F: nw(*stiff, F, modified=True)[0] for F in [1.0, 4.0, 10.0]}
out["newton_soft_F2_residuals"] = nw(*soft, 2.0)[1]

# 3. The two-bar arch: half-span a = 1, rise h = 0.25, EA = 1000. Limit load and the far branch at that load.
a, h, EAa = 1.0, 0.25, 1000.0
L0 = math.hypot(a, h)
P = lambda w: 2 * EAa * (L0 - math.hypot(a, h - w)) / L0 * (h - w) / math.hypot(a, h - w)
ws = np.linspace(0, 2.5 * h, 200001); Ps = np.array([P(x) for x in ws])
i = int(np.argmax(Ps[ws < h])); out["arch_limit"] = [ws[i], Ps[i]]
j = int(np.argmin(Ps)); out["arch_min"] = [ws[j], Ps[j]]
out["arch_far_branch_at_limit"] = brentq(lambda w: P(w) - Ps[i], 2 * h, 3 * h)

# 4. Rotation: small strain vs Green-Lagrange strain under a rigid rotation of 30 degrees
th = math.radians(30); F = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
out["rot30_small"] = (0.5 * (F + F.T) - np.eye(2)).tolist()
out["rot30_green"] = (0.5 * (F.T @ F - np.eye(2))).tolist()

# 5. Incompressible neo-Hookean in uniaxial stretch, mu = 1: nominal stress P = mu (lam - lam^-2). Linear: P = 3 mu (lam - 1).
nh = lambda lam: lam - lam ** -2
out["neo"] = {lam: [nh(lam), 3 * (lam - 1)] for lam in [0.5, 0.8, 1.2, 2.0, 3.0]}
# check the formula by differentiating the energy W = mu/2 (lam^2 + 2/lam - 3) numerically
W = lambda lam: 0.5 * (lam ** 2 + 2 / lam - 3)
out["neo_dW_check"] = [(W(2.0 + 1e-6) - W(2.0 - 1e-6)) / 2e-6, nh(2.0)]

# 6. 1D plasticity with linear hardening. Made-up numbers: E = 15000 MPa, sy = 120 MPa, H = 1500 MPa.
E, sy, H = 15000.0, 120.0, 1500.0
def path(strains):
    ep, al, rows = 0.0, 0.0, []
    for e in strains:
        tr = E * (e - ep); f = abs(tr) - (sy + H * al)
        if f > 0:
            dg = f / (E + H); sg = np.sign(tr); s = tr - E * dg * sg; ep += dg * sg; al += dg
        else:
            s = tr
        rows.append([e, s, ep])
    return rows
prog = [0.015, 0.0, -0.015, 0.0]
out["plastic"] = path(prog)

# 7. Penalty contact: spring k = 1 kN/mm pushes a block toward a wall 1 mm away with F = 3 kN.
k, g0, Fc = 1.0, 1.0, 3.0
out["penalty_pen"] = {kp: (Fc - k * g0) / (k + kp) for kp in [1, 10, 100, 1000, 1e6]}
# augmented Lagrangian with kp = 10: lambda <- lambda + kp * penetration
lam, pens = 0.0, []
for it in range(6):
    u = (Fc + kp * 0 if False else Fc + 10 * g0 - lam) / (k + 10) if True else 0
    pen = max(0.0, u - g0); pens.append(pen); lam = lam + 10 * pen
out["auglag_pen_kp10"] = pens
print(json.dumps(out, indent=1, default=float))
