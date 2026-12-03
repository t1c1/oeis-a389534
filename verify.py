#!/usr/bin/env python3
"""Check a lower-bound certificate and a loop for OEIS A389534(n), exactly.

Shares no code with the solver. Integer and rational arithmetic only.

Usage: python3 verify.py cert_N.json [loop_N.json]
"""
import sys
import json
from fractions import Fraction
from math import ceil


def touching(n, cell):
    cx, cy = cell
    return {(x, y) for x in (cx, cx + 1) for y in (cy, cy + 1) if 1 <= x < n and 1 <= y < n}


def check_cert(path):
    data = json.load(open(path))
    n = data["n"]
    cells = [(cx, cy) for cx in range(n) for cy in range(n)]
    total = Fraction(0)
    charge = {}
    for item in data["cuts"]:
        w = Fraction(item["weight"])
        S = {tuple(p) for p in item["points"]}
        assert w > 0, "weight must be positive"
        assert all(1 <= x < n and 1 <= y < n for x, y in S), "point off the board"
        assert (1, 1) not in S, "cut contains the root"
        assert any(touching(n, c) <= S for c in cells), "cut holds no cell's points"
        total += w
        for (x, y) in S:                       # every king move leaving S
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    q = (x + dx, y + dy)
                    if (dx or dy) and 1 <= q[0] < n and 1 <= q[1] < n and q not in S:
                        e = frozenset(((x, y), q))
                        charge[e] = charge.get(e, Fraction(0)) + w
    worst = max(charge.values())
    assert worst <= 1, f"an edge is charged {worst} > 1"
    bound = 2 * total
    print(f"n={n}: {len(data['cuts'])} cuts, largest edge charge {worst}, "
          f"exact bound {bound} = {float(bound):.6f}, so every loop has length >= {ceil(bound)}")
    return n, ceil(bound)


def check_loop(path, n):
    data = json.load(open(path))
    assert data["n"] == n
    deg, nb, length = {}, {}, 0
    for p, q, m in data["edges"]:
        p, q = tuple(p), tuple(q)
        assert max(abs(p[0] - q[0]), abs(p[1] - q[1])) == 1 and m >= 1, "not a king move"
        assert all(1 <= c < n for c in p + q), "point off the board"
        deg[p] = deg.get(p, 0) + m; deg[q] = deg.get(q, 0) + m
        nb.setdefault(p, set()).add(q); nb.setdefault(q, set()).add(p)
        length += m
    assert all(d % 2 == 0 for d in deg.values()), "odd degree: not a closed walk"
    comp, stack = {(1, 1)}, [(1, 1)]
    while stack:
        for q in nb.get(stack.pop(), ()):
            if q not in comp:
                comp.add(q); stack.append(q)
    assert comp == set(deg), "walk is not connected"
    for cx in range(n):
        for cy in range(n):
            assert touching(n, (cx, cy)) & comp, f"cell {(cx, cy)} untouched"
    if "tour" in data:                         # the ordered tour must use exactly these moves
        tour = [tuple(p) for p in data["tour"]]
        assert tour[0] == tour[-1], "tour does not close"
        used = {}
        for p, q in zip(tour, tour[1:]):
            e = frozenset((p, q))
            used[e] = used.get(e, 0) + 1
        want = {frozenset((tuple(p), tuple(q))): m for p, q, m in data["edges"]}
        assert used == want, "tour and edge list disagree"
    print(f"n={n}: closed walk of length {length} touches all {n * n} cells")
    return length


if __name__ == "__main__":
    n, lower = check_cert(sys.argv[1])
    if len(sys.argv) > 2:
        upper = check_loop(sys.argv[2], n)
        print(f"n={n}: lower bound {lower}, loop {upper} -> "
              + (f"a({n}) = {upper} PROVED" if lower == upper else "GAP REMAINS"))
