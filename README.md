# Erdős #1200 — upper bounds for μ(N), 79 ≤ N ≤ 90

**Outcome: PARTIAL finite result.** Explicit covering systems giving upper
bounds only. This does not solve Erdős Problem #1200 (the Erdős–Ruzsa
conjecture), proves no exact value of μ(N) for N ≥ 79, and is not a prize
claim (no prize is attached to #1200).

## Problem and reformulation

Does there exist $C$ such that for all large $x$ there are primes
$p_i < x$ with $\sum 1/p_i < C$ and residues $a_i \bmod p_i$ covering every
integer $n < x$? A July 2026 working report (erdosproblemaday.com/report/1200)
reformulates this via
$\mu(N) = \min \sum_{p \in P} 1/p$ over prime sets $P \subseteq \{p \le N\}$
with one residue class per prime covering $[1,N]$ ($\infty$ if none):
the conjecture is equivalent to $\limsup \mu(N) < \infty$.

## Result (upper bounds, exact rational costs in `bounds.json`)

| N | μ(N) ≤ | omitted primes |
|---:|---:|---|
| 79, 80 | 1.210400245459 | 2, 17 |
| 81, 82 | 1.225745514002 | 2, 23 |
| 83–85 | 1.222448438230 | 2, 17 |
| 86–88 | 1.228640388695 | 2, 19 |
| 89, 90 | 1.233684393287 | 2, 17 |

Each bound is witnessed by an explicit residue class for every prime
$p \le N$ except the two omitted ones (`bounds.json`); the classes cover
$[1,N]$. In particular $\mu(N) \le 1.2337$ for $79 \le N \le 90$, below
the largest exact value known up to $N=78$, $\mu(58)=1.446031682923\dots$

## Prior record and novelty check (24 December 2026)

Exact $\mu(N)$ was computed for $N \le 40$ in the July 2026 report,
extended to $N \le 64$ in a submission verified 23 December 2026
(e7upng) and to $65 \le N \le 78$ in a submission verified
24 December 2026 (gp9g4n; e.g. $\mu(78)=1.224307482507\dots$), using the
maximal-prime-set method. Searches of erdosproblems.com,
erdosproblemaday submissions, OEIS and Zenodo/DataCite on
24 December 2026 found no values or bounds for $\mu(N)$, $N \ge 79$.
That is a search result, not a priority proof; recheck before relying
on novelty.

## Method, and why exactness is not claimed

Witnesses were found by exhaustive cover search (`cover.c`: branch on the
least uncovered integer, sibling barring, exact capacity pruning) over
prime sets obtained by omitting two primes. We also attempted the exact
maximal-set proof for $N=79$ (`mu2.c`): below the incumbent cost
1.210400245459 there are 43,348 maximal prime sets, and the cover tests
for the hard ones (omitting 2 and another small prime) did not finish
within our time budget (900 s wall under load). Exact $\mu(79)$ is
therefore **not** claimed; it may be strictly below 1.210400245459.

## Verification

`python3 verify.py` — standard library only: checks every witness covers
$[1,N]$, recomputes exact rational costs with `fractions.Fraction`, and
runs negative controls.

## Limitations

Upper bounds only, for $79 \le N \le 90$; no asymptotic or exact claim,
no peer review. AI-assisted; see SUBMISSION.md.
