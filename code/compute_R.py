#!/usr/bin/env python3
"""Exact R(n) for Erdos problem #542.

R(n) = max sum_{a in A} 1/a over A subseteq {2,...,n} with lcm(a,b) > n
for all distinct a,b in A.  (Allowing 1 in A gives max(1, R(n)), since
lcm(1,b)=b<=n; the literature's R(n) is the quantity tabulated here.)

Formulation: binary x_a (2<=a<=n); for every m<=n, sum_{a|m, a>=2} x_a <= 1
(two distinct divisors of m have lcm <= m <= n, and conversely a pair with
lcm(a,b)<=n both divide m=lcm(a,b)).  Solved with HiGHS via scipy.optimize.milp.
The LP relaxation of this divisor-clique formulation and the MILP gap are
recorded for every n; the reported value is the exact Fraction sum of the
returned maximizer, whose feasibility is checked in exact arithmetic.
"""
import csv, json, math, sys, time
from fractions import Fraction
import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy import sparse

def build(n):
    vals = list(range(2, n + 1)); idx = {a: i for i, a in enumerate(vals)}
    rows = []
    for m in range(2, n + 1):
        divs = [d for d in range(2, m + 1) if m % d == 0]
        if len(divs) >= 2:
            rows.append(divs)
    A = sparse.lil_matrix((len(rows), len(vals)))
    for r, row in enumerate(rows):
        for a in row:
            A[r, idx[a]] = 1
    return vals, A.tocsr(), len(rows)

def solve(n):
    vals, A, nr = build(n)
    c = np.array([-1.0 / a for a in vals])
    lp = linprog(c, A_ub=A, b_ub=np.ones(nr), bounds=(0, 1), method="highs")
    res = milp(c, integrality=np.ones(len(vals)), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, np.ones(nr)),
               options={"time_limit": 600, "mip_rel_gap": 0})
    assert res.status == 0, (n, res.message)
    sel = [vals[i] for i in range(len(vals)) if res.x[i] > 0.5]
    # exact feasibility + value
    for i, a in enumerate(sel):
        for b in sel[i + 1:]:
            assert math.lcm(a, b) > n, (n, a, b)
    R = sum(Fraction(1, a) for a in sel)
    return {
        "n": n, "R_fraction": f"{R.numerator}/{R.denominator}",
        "R_decimal": f"{float(R):.15f}", "maximizer": " ".join(map(str, sel)),
        "lp_bound": f"{-lp.fun:.15f}", "lp_minus_ip": f"{(-lp.fun) - float(R):.3e}",
        "mip_gap": res.mip_gap,
    }

def main():
    ns = list(range(2, 201)) + list(range(250, 1001, 50)) + [1500, 2000]
    rows = []
    t0 = time.time()
    for n in ns:
        r = solve(n); rows.append(r)
        print(n, r["R_decimal"], "lp-ip", r["lp_minus_ip"], "gap", r["mip_gap"],
              "elapsed %.1fs" % (time.time() - t0), flush=True)
    with open("data/R_table.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    gt1 = [(r["n"], r["R_fraction"]) for r in rows if Fraction(r["R_fraction"]) > 1]
    print("n with R(n)>1 in table:", gt1)
    print("max R in table:", max(rows, key=lambda r: Fraction(r["R_fraction"]))["n"])
    json.dump({"rows": len(rows), "R_gt_1": gt1}, open("data/summary.json", "w"), indent=1)

if __name__ == "__main__":
    main()
