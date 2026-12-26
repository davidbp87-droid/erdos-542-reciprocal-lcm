#!/usr/bin/env python3
"""Independent verification of data/R_table.csv (Erdos #542).

1. Every tabulated maximizer is feasible (pairwise lcm > n, exact) and its
   exact reciprocal sum equals the tabulated fraction.
2. Exact branch-and-bound maximum-weight independent set (integer weights
   L/a with L=lcm(2..n), clique-cover upper bound, no floating point and no
   external solver) reproduces R(n) for n in {5,11,30,50,80,100,120}.
3. A second MILP formulation (pairwise conflict constraints x_a+x_b<=1
   whenever lcm(a,b)<=n, instead of divisor-clique constraints) reproduces
   R(n) for n in {100,200,500,1000}.
4. Negative controls: corrupted tables / infeasible sets must be rejected.
Prints PASS on success.
"""
import csv, math, sys
from fractions import Fraction

def load():
    with open("data/R_table.csv") as f:
        return {int(r["n"]): r for r in csv.DictReader(f)}

def check_row(n, r):
    sel = [int(x) for x in r["maximizer"].split()]
    assert all(2 <= a <= n for a in sel) and len(set(sel)) == len(sel)
    for i, a in enumerate(sel):
        for b in sel[i + 1:]:
            assert math.lcm(a, b) > n, f"infeasible pair {a},{b} at n={n}"
    s = sum(Fraction(1, a) for a in sel)
    assert s == Fraction(r["R_fraction"]), f"sum mismatch at n={n}"
    assert s <= Fraction(31, 30)
    return s

def mwis_exact(n):
    """Exact MWIS on conflict graph a~b iff lcm(a,b)<=n; weights L/a."""
    vals = list(range(2, n + 1)); m = len(vals)
    L = math.lcm(*vals); W = [L // a for a in vals]  # descending in a order
    adj = [0] * m
    for i, a in enumerate(vals):
        for j in range(i + 1, m):
            if math.lcm(a, vals[j]) <= n:
                adj[i] |= 1 << j; adj[j] |= 1 << i
    blocked = 0; best = 0
    for i in range(m):
        if not (blocked >> i) & 1:
            blocked |= adj[i] | (1 << i); best += W[i]
    def bound(rem):  # greedy clique cover; sum of max weight per clique
        b = 0; r = rem
        while r:
            i = (r & -r).bit_length() - 1  # smallest index = largest weight
            clique = 1 << i; cand = r & adj[i]
            while cand:
                j = (cand & -cand).bit_length() - 1
                clique |= 1 << j; cand &= adj[j]
            b += W[i]; r &= ~clique
        return b
    def rec(rem, cur):
        nonlocal best
        if not rem:
            best = max(best, cur); return
        if cur + bound(rem) <= best:
            return
        r = rem; bi = bd = -1
        while r:
            i = (r & -r).bit_length() - 1; r &= r - 1
            d = (adj[i] & rem).bit_count()
            if d > bd: bd, bi = d, i
        rec(rem & ~(adj[bi] | (1 << bi)), cur + W[bi])
        rec(rem & ~(1 << bi), cur)
    rec((1 << m) - 1, 0)
    return Fraction(best, L)

def pair_milp(n):
    import numpy as np
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy import sparse
    vals = list(range(2, n + 1)); m = len(vals)
    rows = [(i, j) for i, a in enumerate(vals) for j, b in enumerate(vals)
            if j > i and math.lcm(a, b) <= n]
    A = sparse.lil_matrix((len(rows), m))
    for r, (i, j) in enumerate(rows):
        A[r, i] = 1; A[r, j] = 1
    res = milp(np.array([-1.0 / a for a in vals]), integrality=np.ones(m),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), -np.inf, np.ones(len(rows))),
               options={"mip_rel_gap": 0})
    assert res.status == 0 and res.mip_gap == 0.0
    sel = [vals[i] for i in range(m) if res.x[i] > 0.5]
    return sum(Fraction(1, a) for a in sel)

def main():
    table = load()
    for n, r in sorted(table.items()):
        check_row(n, r)
    print(f"feasibility+exact-sum OK for {len(table)} rows")
    assert Fraction(table[5]["R_fraction"]) == Fraction(31, 30)
    assert Fraction(table[11]["R_fraction"]) == Fraction(4699, 4620)
    gt1 = [n for n, r in table.items() if Fraction(r["R_fraction"]) > 1]
    assert gt1 == [5, 11], gt1
    print("R(n)>1 exactly at n=5,11 within table; R(5)=31/30, R(11)=4699/4620")
    for n in [5, 11, 30, 50, 80, 100, 120]:
        v = mwis_exact(n)
        assert v == Fraction(table[n]["R_fraction"]), (n, v)
        print(f"exact B&B agrees at n={n}: R={float(v):.15f}")
    for n in [100, 200, 500, 1000]:
        v = pair_milp(n)
        assert v == Fraction(table[n]["R_fraction"]), (n, v)
        print(f"pair-formulation MILP agrees at n={n}")
    # negative controls
    bad = dict(table[30]); bad["maximizer"] = bad["maximizer"] + " 6"
    try:
        check_row(30, bad); sys.exit("negative control 1 FAILED to reject")
    except AssertionError:
        print("negative control 1 (infeasible maximizer) correctly rejected")
    bad = dict(table[30]); bad["R_fraction"] = "1/1"
    try:
        check_row(30, bad); sys.exit("negative control 2 FAILED to reject")
    except AssertionError:
        print("negative control 2 (wrong fraction) correctly rejected")
    print("PASS")

if __name__ == "__main__":
    main()
