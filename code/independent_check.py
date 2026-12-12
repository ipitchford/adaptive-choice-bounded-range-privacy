"""Independent (non-certified) check of adaptive/predetermined/convolution budgets.

Adaptive: action-restricted Bellman recursion on the x-grid x_i = i*h/M with actions
t = k*h/M, k=0..M.  In exact arithmetic this is a lower bound on A_n; its error is
second order in the action spacing, so successive M show convergence.
Predetermined: brute maximisation over t of the binomial expectation T_t^n f(x)
(B_n = sup_t T_t^n f by the equal-action theorem), refined by golden section.
One-call convolution: FFT power of the discretised one-call representing law,
rounded up and down on the grid (payoff is monotone in the loss) for a bracket.
Written without reference to adaptive.cpp, fixed.py or envelope.py.

Examples:  python3 independent_check.py adaptive 1000 0.1 1024 1e-6
           python3 independent_check.py fixed 939 0.1 1e-6
           python3 independent_check.py conv 100 0.1 20000 1e-6
           python3 independent_check.py convval 707 0.1 20000 8
"""
import sys, math, time
import numpy as np
from scipy.special import gammaln
from scipy.optimize import brentq

def adaptive_profile(n, h, M, cut=True):
    eta = h / M
    t = eta * np.arange(M + 1)
    p = np.expm1(t) / math.expm1(h)
    # grid x_i = i*eta for i = -M .. N ; store i >= -M (reflection for negatives)
    xmax = n * h * h / 8 + 6 * h * math.sqrt(n) + 2 * h if cut else n * h + h
    N = int(math.ceil(xmax / eta)) + 1
    off = 2 * M  # index of x=0 in the padded array; array covers i=-2M..N
    x = eta * np.arange(-off, N + 1)
    F = np.where(x < 0, -np.expm1(x), 0.0)  # f(x) = (1-e^x)_+
    for j in range(n):
        # values needed at x_i - t_k and x_i - t_k + h for i >= -M: indices i-k, i-k+M
        G = np.zeros_like(F)
        base = np.arange(-M, N + 1) + off
        best = np.zeros(base.size)
        for k in range(M + 1):
            v = (1 - p[k]) * F[base - k] + p[k] * F[np.minimum(base - k + M, F.size - 1)]
            np.maximum(best, v, out=best)
        G[base] = best
        # reflection for i in [-2M,-M): A(-y) = 1 - e^{-y} + e^{-y} A(y)
        for i in range(-2 * M, -M):
            y = -i * eta
            G[i + off] = -math.expm1(-y) + math.exp(-y) * G[-i + off]
        if cut:
            G[x > j * h * h / 8 + 6 * h * math.sqrt(j + 1) + h] = 0.0
        F = G
    return x, F

def fixed_value(n, h, x, t):
    p = math.expm1(t) / math.expm1(h)
    i = np.arange(n + 1)
    s = n * t - h * i  # loss
    pay = -np.expm1(np.minimum(x - s, 0.0))
    pay[x - s >= 0] = 0.0
    if p <= 0:
        return float(pay[0])
    if p >= 1:
        return float(pay[-1])
    lw = gammaln(n + 1) - gammaln(i + 1) - gammaln(n - i + 1) + i * math.log(p) + (n - i) * math.log1p(-p)
    return float(np.sum(np.exp(lw) * pay))

def fixed_profile(n, h, x):
    ts = np.linspace(0, h, 2001)
    vals = [fixed_value(n, h, x, t) for t in ts]
    k = int(np.argmax(vals))
    a, b = ts[max(k - 1, 0)], ts[min(k + 1, len(ts) - 1)]
    g = (math.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = fixed_value(n, h, x, c), fixed_value(n, h, x, d)
    for _ in range(80):
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a); fc = fixed_value(n, h, x, c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a); fd = fixed_value(n, h, x, d)
    # piecewise smooth in t: also check binomial-breakpoint candidates of DDR Thm 3
    cand = [max(vals), fc, fd]
    for j in range(n):
        tj = (x + (j + 1) * h) / (n + 1)
        if tj < h:
            cand.append(fixed_value(n, h, x, tj))
    return max(cand)

def eps_of(profile_fn, delta, lo, hi):
    return brentq(lambda x: profile_fn(x) - delta, lo, hi, xtol=1e-13, rtol=1e-14)

def interp_log(x, F):
    m = F > 0
    xs, ls = x[m], np.log(F[m])
    return lambda z: float(np.exp(np.interp(z, xs, ls)))

def conv_profile_bracket(n, h, L):
    """One-call representing law: density e^{s/2}/(4 sinh(h/2)) on [-h,h].  Grid step h/L."""
    L = min(L, (1 << 22) // (2 * n))  # memory cap (~0.5 GB): keep FFT length <= 2^23
    print(f"[conv grid L={L}]")
    eta = h / L
    edges = -h + eta * np.arange(2 * L + 1)
    # integral of e^{s/2}/(4 sinh(h/2)) from -h to s = (e^{s/2}-e^{-h/2})/(2 sinh(h/2))
    cdf = lambda s: (np.exp(s / 2) - math.exp(-h / 2)) / (2 * math.sinh(h / 2))
    w = np.diff(cdf(edges))
    size = n * 2 * L + 1
    N = 1 << int(math.ceil(math.log2(size)))
    pw = np.fft.irfft(np.fft.rfft(w, N) ** n, N)[:size]
    pw = np.maximum(pw, 0)
    # upper: each cell's mass at its right end; lower: at its left end.
    s_lo = n * (-h) + eta * np.arange(size)
    s_hi = s_lo + n * eta
    def prof(x, s):
        pay = -np.expm1(np.minimum(x - s, 0.0))
        return float(np.sum(pw * pay))
    return (lambda x: prof(x, s_lo)), (lambda x: prof(x, s_hi))

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "adaptive":
        n, h, M, delta = int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
        t0 = time.time()
        x, F = adaptive_profile(n, h, M)
        fA = interp_log(x, F)
        eA = eps_of(fA, delta, 0.0, x[-1] - h) if fA(0.0) > delta else 0.0
        print(f"adaptive n={n} h={h} M={M} A(0)={F[np.searchsorted(x, -1e-15)]:.14f} eps={eA:.10f} t={time.time()-t0:.1f}s")
    elif mode == "fixed":
        n, h, delta = int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
        fB = lambda z: fixed_profile(n, h, z)
        eB = eps_of(fB, delta, 0.0, n * h) if fB(0.0) > delta else 0.0
        print(f"fixed n={n} h={h} B(0)={fB(0.0):.14f} eps={eB:.11f}")
    elif mode == "conv":
        n, h, L, delta = int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
        lo, hi = conv_profile_bracket(n, h, L)
        print(f"conv n={n} h={h} L={L} eps in [{eps_of(lo, delta, 0, n*h):.8f}, {eps_of(hi, delta, 0, n*h):.8f}]")
    elif mode == "convval":
        n, h, L, x = int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
        lo, hi = conv_profile_bracket(n, h, L)
        print(f"conv n={n} x={x} C in [{lo(x):.9e}, {hi(x):.9e}]")
