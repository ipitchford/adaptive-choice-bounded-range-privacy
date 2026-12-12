"""Call capacities of standard accountants for n adaptive calls of range h at (eps, delta).

Not a certified computation: mpmath at 50 significant digits, with the optimisation over
the Renyi order done numerically. Every reported capacity is checked at n and n+1 and
the margin is printed, so a rounding-level error would be visible.
Usage: python3 accountants.py H EPS DELTA   (e.g. 0.1 8 1e-6)
"""
import sys
import mpmath as mp

mp.mp.dps = 50


def kov_delta(k, e0, eps):
    # Optimal k-fold composition of e0-DP (Kairouz-Oh-Viswanath), homogeneous case.
    s = mp.mpf(0)
    for l in range(k + 1):
        term = mp.exp((k - l) * e0) - mp.exp(eps + l * e0)
        if term <= 0:
            break
        s += mp.binomial(k, l) * term
    return s / (1 + mp.exp(e0)) ** k


def rdp_br(alpha, h):
    # Worst Renyi divergence of order alpha over the binary range-h experiments, all t in [0,h].
    def val(t):
        p = mp.expm1(t) / mp.expm1(h)
        return mp.log((1 - p) * mp.exp((alpha - 1) * t) + p * mp.exp((alpha - 1) * (t - h))) / (alpha - 1)
    # unimodal in t; golden-section maximisation plus endpoint checks
    a, b = mp.mpf(0), mp.mpf(h)
    g = (mp.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = val(c), val(d)
    for _ in range(120):
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a); fc = val(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a); fd = val(d)
    return max(fc, fd, val(mp.mpf(0)), val(mp.mpf(h)))


def eps_from_rdp(R, delta):
    # Canonne-Kamath-Steinke conversion: eps = R(a) + log(1-1/a) - (log delta + log a)/(a-1), minimised over a>1.
    f = lambda la: (lambda a: R(a) + mp.log1p(-1 / a) - (mp.log(delta) + mp.log(a)) / (a - 1))(1 + mp.exp(la))
    best = min((f(mp.mpf(x) / 10), mp.mpf(x) / 10) for x in range(-80, 80))
    la = best[1]
    lo, hi = la - mp.mpf("0.1"), la + mp.mpf("0.1")
    for _ in range(100):
        m1, m2 = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        if f(m1) < f(m2):
            hi = m2
        else:
            lo = m1
    return min(best[0], f((lo + hi) / 2))


def capacity(ok, start=1):
    lo, hi = 0, start
    while ok(hi):
        lo, hi = hi, hi * 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid):
            lo = mid
        else:
            hi = mid
    return lo


if __name__ == "__main__":
    h, eps, delta = mp.mpf(sys.argv[1]), mp.mpf(sys.argv[2]), mp.mpf(sys.argv[3])
    rho = h * h / 8
    rows = []
    n = capacity(lambda k: kov_delta(k, h, eps) <= delta)
    rows.append(("pure DP with eps0=h, optimal composition (KOV)", n, kov_delta(n, h, eps), kov_delta(n + 1, h, eps), "delta"))
    std = lambda k: k * rho + 2 * mp.sqrt(k * rho * mp.log(1 / delta))
    n = capacity(lambda k: std(k) <= eps)
    rows.append(("zCDP rho=h^2/8, standard conversion", n, std(n), std(n + 1), "eps"))
    zc = lambda k: eps_from_rdp(lambda a: a * k * rho, delta)
    n = capacity(lambda k: zc(k) <= eps)
    rows.append(("zCDP rho=h^2/8, CKS conversion", n, zc(n), zc(n + 1), "eps"))
    cache = {}
    def Rh(a):
        key = mp.nstr(a, 30)
        if key not in cache:
            cache[key] = rdp_br(a, h)
        return cache[key]
    rd = lambda k: eps_from_rdp(lambda a: k * Rh(a), delta)
    n = capacity(lambda k: rd(k) <= eps, start=512)
    rows.append(("exact range-h Renyi curve, CKS conversion", n, rd(n), rd(n + 1), "eps"))
    for name, n, v0, v1, kind in rows:
        print(f"{name}: {n} calls ({kind} at n: {mp.nstr(v0, 8)}; at n+1: {mp.nstr(v1, 8)})")
