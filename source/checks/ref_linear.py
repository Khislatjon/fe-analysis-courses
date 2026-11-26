"""Independent Python reference for the linear FE labs. Written separately from fe.js, so the two can check each other.
Run: python3 ref_linear.py > ref_linear.json"""
import json, math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

out = {}

# 1. Tapered bar: A(x) = A0 (1 - 0.5 x / L), fixed at x = 0, tip force F. Exact tip u = F L / (E A0) * 2 ln 2.
def bar(n, EA, q, F, L=1.0):
    h = L / n
    K = np.zeros((n + 1, n + 1)); f = np.zeros(n + 1)
    gp = [(-1 / math.sqrt(3), 1.0), (1 / math.sqrt(3), 1.0)]
    for e in range(n):
        x0, x1 = e * h, (e + 1) * h
        # exact integral of EA * (1/h)^2 over the element, by 3-point Gauss (EA is at most quadratic here)
        g3 = [(-math.sqrt(0.6), 5 / 9), (0, 8 / 9), (math.sqrt(0.6), 5 / 9)]
        k = sum(w * EA(x0 + (s + 1) / 2 * h) for s, w in g3) * h / 2 / h ** 2
        K[e:e + 2, e:e + 2] += k * np.array([[1, -1], [-1, 1]])
        for s, w in gp:
            x = x0 + (s + 1) / 2 * h; N2 = (s + 1) / 2
            f[e] += w * q(x) * (1 - N2) * h / 2; f[e + 1] += w * q(x) * N2 * h / 2
    f[n] += F
    u = np.zeros(n + 1); u[1:] = np.linalg.solve(K[1:, 1:], f[1:])
    return u

taper = {}
for n in [1, 2, 3, 4, 6, 8, 16]:
    u = bar(n, lambda x: 1 - 0.5 * x, lambda x: 0.0, 1.0)
    taper[n] = u[-1]
out["taper_tip"] = taper
out["taper_exact"] = 2 * math.log(2)

# 2. Uniform load q on a bar (EA = 1, L = 1, F = 0): exact u = q (x - x^2 / 2). Are the FE nodal values exact?
u = bar(4, lambda x: 1.0, lambda x: 1.0, 0.0)
xs = np.linspace(0, 1, 5)
out["uniform_nodes_fe"] = u.tolist()
out["uniform_nodes_exact"] = (xs - xs ** 2 / 2).tolist()
out["uniform_max_node_error"] = float(np.max(np.abs(u - (xs - xs ** 2 / 2))))
# strain error at the fixed end: FE strain in element 1 vs exact strain at x = 0 (exact 1 - x)
out["uniform_strain_elem1_fe"] = float((u[1] - u[0]) / 0.25)
out["uniform_strain_at_0_exact"] = 1.0

# 3. Q4 element written independently: plane stress, square 1 x 1.
def D(E, nu):
    c = E / (1 - nu ** 2); return c * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])

def Bmat(xy, xi, eta):
    dN = 0.25 * np.array([[-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)], [-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)]])
    J = dN @ xy; dx = np.linalg.solve(J, dN)
    B = np.zeros((3, 8)); B[0, 0::2] = dx[0]; B[1, 1::2] = dx[1]; B[2, 0::2] = dx[1]; B[2, 1::2] = dx[0]
    return B, np.linalg.det(J)

def KQ4(xy, E, nu, rule):
    Dm = D(E, nu); K = np.zeros((8, 8)); g = 1 / math.sqrt(3)
    Dn = Dm.copy(); Dn[2, 2] = 0; Ds = np.zeros((3, 3)); Ds[2, 2] = Dm[2, 2]
    if rule == "reduced":
        B, j = Bmat(xy, 0, 0); return 4 * j * B.T @ Dm @ B
    for xi in (-g, g):
        for eta in (-g, g):
            B, j = Bmat(xy, xi, eta); K += j * B.T @ (Dn if rule == "selective" else Dm) @ B
    if rule == "selective":
        B, j = Bmat(xy, 0, 0); K += 4 * j * B.T @ Ds @ B
    return K

sq = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
zeros = {}
for r in ["full", "reduced", "selective"]:
    ev = np.linalg.eigvalsh(KQ4(sq, 1.0, 0.3, r)); zeros[r] = int(np.sum(np.abs(ev) < 1e-9 * ev.max())); out["eig_" + r] = ev.tolist()
out["zero_modes"] = zeros

# 4. Cantilever: L = 10, H = 1, E = 1, nu = 0.3, clamped at x = 0, total shear P = 1 spread over the tip (consistent nodal loads).
def grid_solve(nx, ny, dx, dy, act, rule, fixed, loads, E=1.0, nu=0.3):
    Ke = KQ4(np.array([[0, 0], [dx, 0], [dx, dy], [0, dy]], float), E, nu, rule)
    nid = lambda i, j: j * (nx + 1) + i
    rows, cols, vals = [], [], []
    elems = [(i, j, act(i, j)) for j in range(ny) for i in range(nx) if act(i, j) > 0]
    used = set()
    for i, j, s in elems:
        ns = [nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)]; used.update(ns)
        ds = [d for n in ns for d in (2 * n, 2 * n + 1)]
        for a in range(8):
            for b in range(8):
                rows.append(ds[a]); cols.append(ds[b]); vals.append(s * Ke[a, b])
    nd = 2 * (nx + 1) * (ny + 1)
    K = sp.csr_matrix((vals, (rows, cols)), shape=(nd, nd))
    u = np.zeros(nd); f = np.zeros(nd)
    for d, v in fixed.items(): u[d] = v
    for d, v in loads.items(): f[d] += v
    free = [d for d in range(nd) if (d // 2) in used and d not in fixed]
    fx = list(fixed.keys())
    Kff = K[free][:, free]; rhs = f[free] - K[free][:, fx] @ u[fx]
    try:
        lu = spla.splu(Kff.tocsc())
        u[free] = lu.solve(rhs)
        piv = np.abs(lu.U.diagonal()); ok = piv.min() > 1e-9 * piv.max()
    except RuntimeError:
        ok = False
    return u, K, ok, elems, Ke, nid

def cantilever(nx, ny, rule, L=10.0, H=1.0):
    dx, dy = L / nx, H / ny
    nid = lambda i, j: j * (nx + 1) + i
    fixed = {}
    for j in range(ny + 1): fixed[2 * nid(0, j)] = 0.0; fixed[2 * nid(0, j) + 1] = 0.0
    loads = {}
    for j in range(ny + 1): loads[2 * nid(nx, j) + 1] = loads.get(2 * nid(nx, j) + 1, 0) + (0.5 if j in (0, ny) else 1.0) / ny * (-1)
    u, K, ok, *_ = grid_solve(nx, ny, dx, dy, lambda i, j: 1, rule, fixed, loads)
    tip = -np.mean([u[2 * nid(nx, j) + 1] for j in range(ny + 1)])
    return tip, ok

E, nu, L, H = 1.0, 0.3, 10.0, 1.0
I = H ** 3 / 12; G = E / (2 * (1 + nu))
beam = L ** 3 / (3 * E * I) + L / (5 / 6 * G * H)
out["beam_theory"] = beam
cant = {}
for rule in ["full", "reduced", "selective"]:
    for nx, ny in [(5, 1), (10, 1), (20, 1), (40, 1), (10, 2), (20, 2), (40, 4), (80, 8)]:
        tip, ok = cantilever(nx, ny, rule)
        cant[f"{rule}_{nx}x{ny}"] = [tip / beam, bool(ok)]
out["cantilever_ratio"] = cant
def cant_nu(nu):
    I = 1 / 12; G = 1 / (2 * (1 + nu)); bt = 1000 / (3 * I) + 10 / (5 / 6 * G)
    nx, ny = 40, 1; dx, dy = 10 / nx, 1 / ny; nid = lambda i, j: j * (nx + 1) + i
    fixed = {}
    for j in range(ny + 1): fixed[2 * nid(0, j)] = 0.0; fixed[2 * nid(0, j) + 1] = 0.0
    loads = {2 * nid(nx, 0) + 1: -0.5, 2 * nid(nx, 1) + 1: -0.5}
    u, *_ = grid_solve(nx, ny, dx, dy, lambda i, j: 1, "selective", fixed, loads, nu=nu)
    return -np.mean([u[2 * nid(nx, j) + 1] for j in range(ny + 1)]) / bt
out["selective_40x1_nu0"] = cant_nu(0.0)
out["selective_40x1_nu03_vs_1_minus_nu2"] = [cant_nu(0.3), 1 - 0.09]

# 5. L-shaped bracket: a 2 x 2 square with the top-right 1 x 1 quarter removed. Bottom edge fixed.
# Load: uniform downward pull on the right end face (x = 2, 0 <= y <= 1), total 1. n elements per unit length.
def lshape(n, rule="full"):
    N = 2 * n; h = 1.0 / n
    act = lambda i, j: 0 if (i >= n and j >= n) else 1
    nid = lambda i, j: j * (N + 1) + i
    fixed = {}
    for i in range(N + 1): fixed[2 * nid(i, 0)] = 0.0; fixed[2 * nid(i, 0) + 1] = 0.0
    # fix the top edge of the vertical arm instead? We clamp the top of the left arm (y = 2) and load the right arm end.
    fixed = {}
    for i in range(n + 1): fixed[2 * nid(i, N)] = 0.0; fixed[2 * nid(i, N) + 1] = 0.0
    loads = {}
    for j in range(n + 1): loads[2 * nid(N, j) + 1] = -(0.5 if j in (0, n) else 1.0) / n
    u, K, ok, elems, Ke, nid2 = grid_solve(N, N, h, h, act, rule, fixed, loads)
    Dm = D(1.0, 0.3); B0, _ = Bmat(np.array([[0, 0], [h, 0], [h, h], [0, h]], float), 0, 0)
    vm = {}
    for i, j, s in elems:
        ns = [nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)]
        ds = [d for m in ns for d in (2 * m, 2 * m + 1)]
        sg = Dm @ (B0 @ u[ds]); vm[(i, j)] = math.sqrt(sg[0] ** 2 - sg[0] * sg[1] + sg[1] ** 2 + 3 * sg[2] ** 2)
    corner = max(vm[(n - 1, n - 1)], vm.get((n, n - 1), 0), vm.get((n - 1, n), 0))
    # a point away from the corner: element containing (0.25, 1.75), on the clamped arm near its outer edge
    px, py = 1.5, 0.875; i, j = int(px / h), int(py / h)
    ns = [nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)]; ds = [d for m in ns for d in (2 * m, 2 * m + 1)]
    Bp, _ = Bmat(np.array([[0, 0], [h, 0], [h, h], [0, h]], float), 2 * (px / h - i) - 1, 2 * (py / h - j) - 1)
    sg = Dm @ (Bp @ u[ds]); far = math.sqrt(sg[0] ** 2 - sg[0] * sg[1] + sg[1] ** 2 + 3 * sg[2] ** 2)
    tip = -np.mean([u[2 * nid(N, j) + 1] for j in range(n + 1)])
    return tip, corner, far, len(elems)

lres = {}
for n in [2, 4, 8, 16, 32]:
    lres[n] = lshape(n)
out["lshape"] = {str(k): v for k, v in lres.items()}
print(json.dumps(out, indent=1, default=float))
