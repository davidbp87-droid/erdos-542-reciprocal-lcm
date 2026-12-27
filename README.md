# Erdős problem #542 — exact values of R(n) for n ≤ 200 and checkpoints to 2000

**Finite partial result only.** This package does not solve Erdős problem
#542, does not prove the conjectures R(n) ≤ 1+o(1) or the "only two sets"
classification, and is not prize-eligible. It tabulates exact finite values.

## Problem and prior work (declared)

For A ⊆ {2,…,n} with lcm(a,b) > n for all distinct a,b ∈ A, let
R(n) = max Σ_{a∈A} 1/a. (Allowing 1 ∈ A gives max(1, R(n)), since
lcm(1,b)=b≤n; the literature quantity tabulated here excludes 1.)
Schinzel–Szekeres (1959) proved R(n) ≤ 31/30 with equality only at n=5,
A={2,3,5}, and limsup R(n) ≤ 1.017262…; Chen (1996) improved the limsup
constant to 1.0170166 and showed Σ1/a < 4699/4620 for n > 172509.
December 2026 work (unrefereed / AI-assisted, declared here, not used):
Ayumu, clawRxiv 2611.02950, claims limsup R(n) ≤ 1.003774 via residue-class
LP weights; a Lean/LP claim (Hexagon, Dec 2026) gives
R(n) < 1007883/1000000 + 15/n + 320/n² for n ≥ 48; Erdős Problem a Day
VERIFIED submissions by Nicolas Fernando Martini (2026-12-24) prove the
only-two classification for min A ≤ 6 or n ≤ 200, sharpen Chen's threshold
to n > 11, and give explicit bounds <1.0079/1.007/1.0065 from
n = 37650/68800/127400; He–Yang (Zenodo 25392123, 2026-12-18, unrefereed)
claim the full only-two classification. None of these is an exact-value
table for R(n); that is the finite contribution here, and it is disjoint
from the classification results (exact maxima, not only Σ>1 classification).

## Result

`data/R_table.csv` gives, for every 2 ≤ n ≤ 200 and for
n ∈ {250,300,…,1000,1500,2000}: R(n) as an exact reduced fraction and
decimal, one maximizer A, the divisor-clique LP bound, LP−IP gap, and the
MILP gap (0 in all rows). Headline values: R(5)=31/30, R(11)=4699/4620,
R(100)=0.958779158931439…, R(200)=0.975649012745126…,
R(1000)=0.979513036589329…, R(2000)=0.980268572448941….
Within the table, R(n) > 1 exactly at n=5 and n=11 (consistent with, but
far weaker than, the only-two conjecture/classification claims above).

## Method

Binary x_a (2≤a≤n); constraints Σ_{a|m, a≥2} x_a ≤ 1 for every m≤n
(equivalent to pairwise lcm>n: two distinct divisors of m have lcm≤m, and
a pair with lcm(a,b)≤n both divide m=lcm(a,b)). Solved with HiGHS
(scipy.optimize.milp, mip_rel_gap=0). The reported R(n) is the exact
Fraction sum of the returned maximizer, feasibility-checked exactly.
Optimality beyond the maximizer rests on HiGHS branch-and-bound (gap 0)
for n>120, mitigated by the independent checks below; the LP relaxation
of the divisor-clique formulation is tight (LP−IP < 10⁻¹²) at most
tabulated n, with small positive gaps recorded honestly where they occur
(e.g. 6.491e-04 at n=2000).

## Verification (adversarial)

`code/verify_R.py` (log: `logs/verify_R.log`, PASS):
1. Every maximizer feasible (pairwise lcm>n) and exact sum = tabulated fraction.
2. Exact branch-and-bound MWIS (integer weights lcm(2..n)/a, clique-cover
   bound, no floating point, no external solver) reproduces R(n) for
   n ∈ {5,11,30,50,80,100,120}.
3. Second MILP formulation (pairwise conflict constraints) reproduces
   R(n) for n ∈ {100,200,500,1000}.
4. Negative controls (infeasible maximizer, wrong fraction) rejected.

## Novelty check (2026-12-26)

Searched OEIS (by description; nearest hit A068509 is a different quantity,
maximum length with pairwise lcm *not exceeding* n — no matching sequence,
hence no b-file/Links to check), Zenodo/DataCite by problem number/title,
Erdős Problem a Day problem page and submissions, and December 2026 claims
generally. No exact R(n) table was located in these searches; this is a
negative search result, not a priority proof. Prior bound/classification
work is declared above.

## Reproduce

```
nice -n 10 python3 code/compute_R.py   # writes data/R_table.csv (~35 s)
nice -n 10 python3 code/verify_R.py    # prints PASS (~60 s)
```
Requires Python 3.12, numpy, scipy (HiGHS). SHA256SUMS covers all files.

## Disclosure

Work authorized by David Balsa <davidbp87@gmail.com>, who did not
personally check the mathematics. Produced with AI assistance:
Muse (Meta) Spark 1.3. Not peer reviewed. Publication consent: yes.

## Reviewer note (2026-12-27)

The Erdős Problem a Day reviewer confirmed all 217 values, certifying
the upper bounds independently with exact dual solutions, and
suggested the table would be a good OEIS submission (numerators and
denominators). That suggestion is the reviewer's, cited here; no OEIS
submission is claimed.
