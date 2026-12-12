#!/usr/bin/env python3
"""Practitioner calculator: how many range-h calls fit in a total (eps, delta) budget?

Usage:  python3 -B calculator.py P Q EPS DELTA [--m 256] [--compare]
        (range h = P/Q, e.g. 1 10 8 1e-6 for h = 0.1)

Certified outputs (under the arithmetic assumptions in README.md):
  * predetermined capacity N_B: largest n with B_n(eps) <= delta, using fixed.py;
  * adaptive capacity N_A: largest n with A_n(eps) <= delta, using adaptive.cpp.
Each is settled by an upper bound at N and a lower bound at N+1; both profiles are
nondecreasing in n, so the two inequalities fix the integer.  If the enclosure at
mesh m cannot separate the two neighbours the script says so (rerun with larger --m).

Uncertified outputs (printed with a label):
  * the rule of thumb N_A ~ N_B - (a/mu) ln N_B, with a/mu close to 1/9;
  * with --compare, call capacities of standard accountants (accountants.py).

Needs Python 3.11+, a C++20 compiler and GMP (set CPPFLAGS/LDFLAGS if GMP is not on the
default paths, e.g. CPPFLAGS=-I/opt/homebrew/include LDFLAGS=-L/opt/homebrew/lib).
"""
import argparse, csv, math, subprocess, tempfile
from decimal import Decimal as D
from fractions import Fraction as F
from pathlib import Path
from run import compile_cpp
from fixed import evaluate

assert __debug__, "keep assertions enabled"


def constants(h):
    p = 1 / h - 1 / math.expm1(h)
    mu = math.log(math.expm1(h) / h) - 1 + h / math.expm1(h)
    b2 = h * h * p * (1 - p)
    d = h * (1 - 2 * p) / (2 * b2)
    return mu, b2, d * d * b2 / 2


def adaptive_bounds(exe, tmp, n, p, q, m, eps):
    """Lower bound on A_n at the first grid point >= eps, upper bound at the last grid point <= eps."""
    step = F(p, q * m)
    x = F(eps)
    i_dn = math.floor(x / step)
    i_up = math.ceil(x / step)
    subprocess.run([str(exe), str(n), str(p), str(q), str(m), str(tmp / "c")], check=True,
                   stdout=subprocess.DEVNULL)
    lo = hi = None
    with (tmp / f"c{n}.csv").open() as f:
        for r in csv.DictReader(f):
            i = int(r["index"])
            if i == i_dn:
                hi = D(float(r["high"]))   # A_n decreasing: A_n(eps) <= A_n(x_{i_dn})
            if i == i_up:
                lo = D(float(r["low"]))    # A_n(eps) >= A_n(x_{i_up})
                break
    if lo is None:          # beyond the retained grid the profile is below 1e-20
        lo = D(0)
    if hi is None:
        hi = D("1e-20")
    if x >= n * F(p, q):    # exact support bound: the loss never exceeds n*h
        hi = D(0)
    return lo, hi


def capacity(decide, guess):
    """decide(n) -> +1 if certainly passes, -1 if certainly exceeds, 0 if undecided."""
    lo, hi = 0, max(2, guess)
    while decide(hi) > 0:
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        s = decide(mid)
        if s == 0:
            return None, mid
        lo, hi = (mid, hi) if s > 0 else (lo, mid)
    return lo, None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("p", type=int); ap.add_argument("q", type=int)
    ap.add_argument("eps"); ap.add_argument("delta")
    ap.add_argument("--m", type=int, default=256)
    ap.add_argument("--compare", action="store_true")
    a = ap.parse_args()
    h = a.p / a.q
    delta = D(a.delta)
    mu, b2, coef = constants(h)
    guess = max(2, int(float(a.eps) / mu))

    def decide_B(n):
        lo, hi = evaluate(n, str(D(a.p) / D(a.q)), a.eps)
        return 1 if hi <= delta else (-1 if lo > delta else 0)
    NB, bad = capacity(decide_B, guess)
    print(f"h = {a.p}/{a.q}, eps = {a.eps}, delta = {a.delta}")
    print(f"constants: mu = {mu:.6g}, b^2 = {b2:.6g}, a = {coef:.6g}, a/mu = {coef/mu:.4f}")
    print(f"predetermined capacity N_B = {NB}  [certified]" if NB is not None
          else f"predetermined: undecided near n = {bad}")

    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t); exe = tmp / "adaptive"; compile_cpp(exe)
        def decide_A(n):
            lo, hi = adaptive_bounds(exe, tmp, n, a.p, a.q, a.m, a.eps)
            return 1 if hi <= delta else (-1 if lo > delta else 0)
        NA, bad = capacity(decide_A, NB or guess)
    print(f"adaptive capacity N_A = {NA}  [certified, mesh m = {a.m}]" if NA is not None
          else f"adaptive: undecided near n = {bad}; rerun with larger --m")
    if NB:
        est = NB - coef / mu * math.log(NB)
        print(f"rule of thumb N_B - (a/mu) ln N_B = {est:.2f}  [uncertified]")
    if a.compare:
        import accountants as acc, mpmath as mp
        hh, ee, dd = mp.mpf(a.p) / a.q, mp.mpf(a.eps), mp.mpf(a.delta)
        rho = hh * hh / 8
        print("standard accountants [uncertified, 50-digit mpmath]:")
        print("  pure DP eps0=h, optimal composition:", acc.capacity(lambda k: acc.kov_delta(k, hh, ee) <= dd))
        print("  zCDP rho=h^2/8, standard conversion:",
              acc.capacity(lambda k: k * rho + 2 * mp.sqrt(k * rho * mp.log(1 / dd)) <= ee))
        print("  zCDP rho=h^2/8, CKS conversion:",
              acc.capacity(lambda k: acc.eps_from_rdp(lambda al: al * k * rho, dd) <= ee))


if __name__ == "__main__":
    main()
