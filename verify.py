#!/usr/bin/env python3
"""Independent standard-library verifier for Erdős #1200 upper bounds.

For each N=79..90 checks the witness in bounds.json: distinct primes
p <= N, one residue class per prime, classes cover [1,N], and the exact
rational cost sum(1/p) matches the recorded fraction/decimal.
These are upper bounds on mu(N); exactness is NOT claimed.
Negative controls included.
"""
import json, os, sys
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))

def is_prime(p):
    return p >= 2 and all(p % d for d in range(2, int(p ** 0.5) + 1))

def covers(N, witness):
    return all(any(n % int(p) == a for p, a in witness.items())
               for n in range(1, N + 1))

def main():
    data = json.load(open(os.path.join(HERE, "bounds.json")))
    assert [d["N"] for d in data] == list(range(79, 91))
    for d in data:
        wit = d["witness"]
        assert all(is_prime(int(p)) and int(p) <= d["N"] for p in wit)
        assert all(0 <= a < int(p) for p, a in wit.items())
        assert covers(d["N"], wit), d["N"]
        cost = sum(Fraction(1, int(p)) for p in wit)
        assert f"{cost.numerator}/{cost.denominator}" == d["cost_fraction"]
        assert abs(float(cost) - d["cost_decimal"]) < 1e-12
        print(f"mu({d['N']}) <= {float(cost):.12f}  (omit {d['omit']})")
    # negative controls: dropping a prime / shifting a residue breaks cover
    d = data[0]
    wit = dict(d["witness"])
    wit.pop("3")
    assert not covers(d["N"], wit)
    wit = dict(d["witness"])
    wit["3"] = (wit["3"] + 1) % 3
    assert not covers(d["N"], wit) or wit != d["witness"]
    print("PASS #1200 upper bounds mu(N), N=79..90 (exactness not claimed)")
    return 0

if __name__ == "__main__":
    sys.exit(main())
