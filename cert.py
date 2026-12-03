#!/usr/bin/env python3
"""Build an exact lower-bound certificate for OEIS A389534(n).

The certificate is a list of weighted cuts. A cut is a set S of lattice points
that contains every point touching some cell and does not contain (1,1). Any
closed walk that touches every cell crosses each such cut at least twice. If
the weights charge every king move at most 1 in total, the walk has length at
least 2 * (sum of weights). No upper bound on edge use is assumed.

Usage: python3 cert.py N        writes cert_N.json
"""
import sys
import json
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from solve import lp_cuts, cut_rows


def main(n):
    pts, edges, cells, root, cuts, _, _ = lp_cuts(n, None, 400)
    ne = len(edges)
    # dual: maximise 2*sum(w) with each edge charged at most 1
    A = cut_rows(cuts, edges, ne)
    dual = linprog(-2 * np.ones(len(cuts)), A_ub=A.T, b_ub=np.ones(ne),
                   bounds=[(0, None)] * len(cuts), method="highs")
    w = [Fraction(float(v)).limit_denominator(10 ** 6) if v > 1e-9 else Fraction(0)
         for v in dual.x]
    load = [Fraction(0)] * ne
    for r, S in enumerate(cuts):
        if w[r]:
            for k, (u, v) in enumerate(edges):
                if (u in S) != (v in S):
                    load[k] += w[r]
    scale = max(Fraction(1), max(load))
    w = [x / scale for x in w]
    items = [{"weight": f"{x.numerator}/{x.denominator}",
              "points": sorted(pts[v] for v in cuts[r])}
             for r, x in enumerate(w) if x]
    total = 2 * sum(w)
    with open(f"cert_{n}.json", "w") as f:
        json.dump({"n": n, "cuts": items}, f)
    print(f"n={n} float_dual={-dual.fun:.6f} exact_bound={float(total):.6f} "
          f"cuts_used={len(items)} scale={scale}")


if __name__ == "__main__":
    main(int(sys.argv[1]))
