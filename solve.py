#!/usr/bin/env python3
"""Shortest closed loop touching every cell of an n x n grid (OEIS A389534).

Model: a closed walk of king moves on the lattice points
(1..n-1)^2; a point touches the four cells around it; minimise the moves.

Method: (1) cutting planes on the linear relaxation, separated by max-flow;
(2) one integer programme that carries those cuts plus a flow system forcing
every cell to be touched by a point connected to the root, so a single solve
is exact; (3) an independent check of the returned loop.

Usage: python3 solve.py N [TIME_LIMIT_SECONDS] [--nosym] [--cutoff=T]
"""
import sys
import time
import json
from collections import deque
import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy.sparse import csr_matrix, lil_matrix


def build(n):
    pts = [(x, y) for x in range(1, n) for y in range(1, n)]
    idx = {p: k for k, p in enumerate(pts)}
    edges = []
    for (x, y) in pts:
        for dx, dy in ((1, 0), (0, 1), (1, 1), (1, -1)):
            q = (x + dx, y + dy)
            if q in idx:
                edges.append((idx[(x, y)], idx[q]))
    cells = {}
    for cx in range(n):
        for cy in range(n):
            cells[(cx, cy)] = [idx[(x, y)] for x in (cx, cx + 1) for y in (cy, cy + 1)
                               if (x, y) in idx]
    return pts, idx, edges, cells


def min_cut(nv, adj, cap, root, sinks, need=2.0):
    """Max flow root -> sinks. Returns (flow, sink_side_set) once flow < need is certain."""
    res = dict(cap)
    sinkset = set(sinks)
    flow = 0.0
    while flow < need - 1e-7:
        prev = {root: None}
        dq = deque([root])
        hit = None
        while dq and hit is None:
            u = dq.popleft()
            for v in adj[u]:
                if v not in prev and res[(u, v)] > 1e-9:
                    prev[v] = u
                    if v in sinkset:
                        hit = v
                        break
                    dq.append(v)
        if hit is None:
            return flow, set(range(nv)) - set(prev)
        b, v = float("inf"), hit
        while prev[v] is not None:
            b = min(b, res[(prev[v], v)]); v = prev[v]
        v = hit
        while prev[v] is not None:
            res[(prev[v], v)] -= b; res[(v, prev[v])] += b; v = prev[v]
        flow += b
    return flow, None


def cut_rows(cut_list, edges, ncols):
    cr, cc = [], []
    for r, S in enumerate(cut_list):
        for k, (u, v) in enumerate(edges):
            if (u in S) != (v in S):
                cr.append(r); cc.append(k)
    return csr_matrix((np.ones(len(cr)), (cr, cc)), shape=(len(cut_list), ncols))


def lp_cuts(n, ub, max_rounds, log=True):
    """Cutting planes on the linear relaxation. Returns the cuts and the last bound."""
    t0 = time.time()
    pts, idx, edges, cells = build(n)
    nv, ne = len(pts), len(edges)
    root = idx[(1, 1)]
    adj = {v: [] for v in range(nv)}
    for (u, v) in edges:
        adj[u].append(v); adj[v].append(u)
    cuts, seen = [], set()

    def add_cut(S):
        S = frozenset(S)
        if root in S or S in seen:
            return 0
        seen.add(S); cuts.append(S)
        return 1

    for touching in cells.values():
        add_cut(touching)
    for rounds in range(1, max_rounds + 1):
        A = cut_rows(cuts, edges, ne)
        res = linprog(np.ones(ne), A_ub=-A, b_ub=-2 * np.ones(len(cuts)),
                      bounds=[(0, ub)] * ne, method="highs")
        cap = {}
        for k, (u, v) in enumerate(edges):
            cap[(u, v)] = cap[(v, u)] = float(res.x[k])
        new = 0
        for touching in cells.values():
            if root not in touching:
                S = min_cut(nv, adj, cap, root, touching)[1]
                if S is not None:
                    new += add_cut(S)
        if log:
            print(f"n={n} lp round={rounds} bound={res.fun:.4f} cuts={len(cuts)} new={new} "
                  f"t={time.time() - t0:.1f}s", flush=True)
        if new == 0:
            break
    return pts, edges, cells, root, cuts, res.fun, rounds


def solve(n, tlimit=None, sym=True, log=True, cutoff=None):
    t0 = time.time()
    pts, edges, cells, root, cuts, lpval, rounds = lp_cuts(n, 2, 200, log)
    nv, ne = len(pts), len(edges)
    # ---- phase 2: one exact integer programme
    cell_list = list(cells.items())
    zpairs = [(ci, v) for ci, (_, touching) in enumerate(cell_list) for v in touching]
    nz = len(zpairs)
    X, D, F, Z = 0, ne, ne + nv, ne + nv + 2 * ne
    ncols = Z + nz
    bigm = float(len(cell_list))
    cost = np.zeros(ncols); cost[:ne] = 1
    lb = np.zeros(ncols); ub = np.full(ncols, np.inf)
    ub[:ne] = 2; ub[D:D + nv] = 8; ub[Z:] = 1
    integrality = np.zeros(ncols); integrality[:ne + nv] = 1
    cons = []
    deg = lil_matrix((nv, ncols))
    for k, (u, v) in enumerate(edges):
        deg[u, X + k] += 1; deg[v, X + k] += 1
    for v in range(nv):
        deg[v, D + v] = -2
    cons.append(LinearConstraint(deg.tocsr(), 0, 0))
    cons.append(LinearConstraint(cut_rows(cuts, edges, ncols), 2, np.inf))
    capm = lil_matrix((ne, ncols))                      # f_uv + f_vu <= M x_e
    for k in range(ne):
        capm[k, F + 2 * k] = 1; capm[k, F + 2 * k + 1] = 1; capm[k, X + k] = -bigm
    cons.append(LinearConstraint(capm.tocsr(), -np.inf, 0))
    asg = lil_matrix((len(cell_list), ncols))           # each cell assigned once
    for j, (ci, v) in enumerate(zpairs):
        asg[ci, Z + j] = 1
    cons.append(LinearConstraint(asg.tocsr(), 1, 1))
    bal = lil_matrix((nv, ncols))                       # inflow - outflow = demand
    for k, (u, v) in enumerate(edges):                  # arc 2k: u->v, arc 2k+1: v->u
        bal[v, F + 2 * k] += 1; bal[u, F + 2 * k] -= 1
        bal[u, F + 2 * k + 1] += 1; bal[v, F + 2 * k + 1] -= 1
    for j, (ci, v) in enumerate(zpairs):
        bal[v, Z + j] -= 1
    keep = [v for v in range(nv) if v != root]
    cons.append(LinearConstraint(bal.tocsr()[keep], 0, 0))
    if sym:                                             # one representative per symmetry class
        s = np.zeros((3, ncols))
        for k, (u, v) in enumerate(edges):
            (x1, y1), (x2, y2) = pts[u], pts[v]
            s[0, k] = x1 + x2 - n
            s[1, k] = y1 + y2 - n
            if y1 == y2:
                s[2, k] = -1                            # horizontal
            elif x1 == x2:
                s[2, k] = 1                             # vertical
        cons.append(LinearConstraint(csr_matrix(s), -np.inf, 0))
    if cutoff is not None:                              # ask only for loops of length <= cutoff
        row = np.zeros((1, ncols)); row[0, :ne] = 1
        cons.append(LinearConstraint(csr_matrix(row), -np.inf, cutoff))
    opts = {"mip_rel_gap": 0.0, "disp": bool(log)}
    if tlimit:
        opts["time_limit"] = tlimit
    res = milp(cost, constraints=cons, integrality=integrality, bounds=Bounds(lb, ub),
               options=opts)
    out = {"n": n, "lp_bound": round(lpval, 3), "lp_rounds": rounds, "cuts": len(cuts),
           "solver_status": int(res.status), "message": res.message,
           "seconds": round(time.time() - t0, 1), "symmetry": sym}
    bound = getattr(res, "mip_dual_bound", None)
    if bound is not None:
        out["dual_bound"] = float(bound)
    if res.x is None:
        out["status"] = "infeasible" if res.status == 2 else "unfinished"
        return out
    x = np.rint(res.x[:ne]).astype(int)
    used = [(pts[u], pts[v], int(x[k])) for k, (u, v) in enumerate(edges) if x[k] > 0]
    out["value"] = int(x.sum())
    out["status"] = "optimal" if res.status == 0 else "unfinished"
    out["edges"] = used
    out["check"] = check(n, used)
    return out


def check(n, used):
    """Independent check: even degrees, root component touches every cell."""
    deg, nb = {}, {}
    for p, q, m in used:
        deg[p] = deg.get(p, 0) + m; deg[q] = deg.get(q, 0) + m
        nb.setdefault(p, set()).add(q); nb.setdefault(q, set()).add(p)
    if any(d % 2 for d in deg.values()):
        return "odd degree"
    comp, stack = {(1, 1)}, [(1, 1)]
    while stack:
        for q in nb.get(stack.pop(), ()):
            if q not in comp:
                comp.add(q); stack.append(q)
    for cx in range(n):
        for cy in range(n):
            if not any((x, y) in comp for x in (cx, cx + 1) for y in (cy, cy + 1)):
                return f"cell {(cx, cy)} untouched"
    length = sum(m for p, q, m in used if p in comp)
    return f"ok length {length}"


if __name__ == "__main__":
    n = int(sys.argv[1])
    args = [a for a in sys.argv[2:] if not a.startswith("--")]
    tl = float(args[0]) if args else None
    cut = [int(a.split("=")[1]) for a in sys.argv if a.startswith("--cutoff=")]
    out = solve(n, tl, sym="--nosym" not in sys.argv, cutoff=cut[0] if cut else None)
    print("RESULT " + json.dumps({k: v for k, v in out.items() if k != "edges"}), flush=True)
    if out.get("edges"):
        with open(f"loop_{n}.json", "w") as f:
            json.dump(out, f)
