"""Numerical check of the second-order expansion of the Laplace transform of

    K_* = T_1 + sum_{i=2}^n (T_i - T_{i-1})_+ + sum_{i=1}^n L_i ,

where the T_i are independent exponential variables of mean 1 and, given T_i,
L_i is the time by which the protected child outlives its parent: the parent
gives birth at rate r, the first birth is kept with probability 1-2/d, and the
child lives an exponential time of mean 1.

The claim is
    (1/n) log E exp(-s K_*)  ->  -s/2 - s E L + 5 s^2/24 + O(s^3 + s^2 r).

The limit on the left is the logarithm of the largest eigenvalue of the kernel
    k(a,b) = exp(-s (b-a)_+) phi(b) exp(-b),   phi(b) = E[exp(-s L) | T = b],
which is computed here by power iteration on a grid.

The constants Var g(T) = 1/3 for g(t) = t - 1 + 2 exp(-t) and
E Var((T-a)_+ + (c-T)_+ | a, c) = 1/2 are also checked by quadrature.
"""
from math import exp, log

TMAX = 40.0
NPTS = 8001


def simpson_weights(n, h):
    w = [0.0] * n
    for i in range(n):
        w[i] = (1 if i in (0, n - 1) else (4 if i % 2 == 1 else 2)) * h / 3.0
    return w


def phi(b, s, r, d):
    # E[exp(-sL) | T=b] = 1 - (1-2/d) (s/(1+s)) r (e^{-rb} - e^{-b})/(1-r)
    return 1.0 - (1.0 - 2.0 / d) * (s / (1.0 + s)) * r * (exp(-r * b) - exp(-b)) / (1.0 - r)


def cumulative(y, h):
    """integrals of y over [t_0, t_i] for all i, third-order panel rule"""
    n = len(y)
    out = [0.0] * n
    for i in range(n - 1):
        if i <= n - 3:
            panel = (5 * y[i] + 8 * y[i + 1] - y[i + 2]) * h / 12.0
        else:
            panel = (-y[i - 1] + 8 * y[i] + 5 * y[i + 1]) * h / 12.0
        out[i + 1] = out[i] + panel
    return out


def top_eigenvalue(s, r, d):
    # (K f)(a) = int_0^a psi f + exp(s a) int_a^infty exp(-s b) psi(b) f(b) db,
    # psi(b) = phi(b) exp(-b); both integrals have smooth integrands.
    h = TMAX / (NPTS - 1)
    t = [i * h for i in range(NPTS)]
    psi = [phi(x, s, r, d) * exp(-x) for x in t]
    es = [exp(-s * x) for x in t]
    f = [1.0] * NPTS
    lam = 1.0
    for _ in range(2000):
        g = [psi[j] * f[j] for j in range(NPTS)]
        ge = [es[j] * g[j] for j in range(NPTS)]
        pre = cumulative(g, h)
        cum = cumulative(ge, h)
        total = cum[-1]
        new = [pre[i] + (total - cum[i]) / es[i] for i in range(NPTS)]
        lam_new = new[0] / f[0]
        f = [x / new[0] for x in new]
        if abs(lam_new - lam) < 1e-14:
            lam = lam_new
            break
        lam = lam_new
    return lam


def constants():
    h = 0.02
    n = 2001
    t = [i * h for i in range(n)]
    w = simpson_weights(n, h)
    dens = [exp(-x) * wi for x, wi in zip(t, w)]
    g = [x - 1 + 2 * exp(-x) for x in t]
    mean_g = sum(gi * p for gi, p in zip(g, dens))
    var_g = sum((gi - mean_g) ** 2 * p for gi, p in zip(g, dens))
    # v(a,c) in closed form
    step = 8
    idx = list(range(0, n, step))
    h2 = h * step
    w2 = simpson_weights(len(idx), h2)
    ev = 0.0
    for ia, wa in zip(idx, w2):
        a = t[ia]
        for ic, wc in zip(idx, w2):
            c = t[ic]
            m = exp(-a) + c - 1 + exp(-c)
            second = 2 * exp(-a) + c * c - 2 * c + 2 - 2 * exp(-c)
            if c > a:
                ell = c - a
                second += 2 * exp(-a) * (ell - 2 + exp(-ell) * (ell + 2))
            ev += (second - m * m) * exp(-a - c) * wa * wc
    return mean_g, var_g, ev


def main():
    mean_g, var_g, ev = constants()
    print("E g(T) = %.8f (claim 1)   Var g(T) = %.8f (claim 1/3)   E v = %.6f (claim 1/2)"
          % (mean_g, var_g, ev))
    print("per-site variance (Var g + E v)/2 = %.6f (claim 5/12 = %.6f)" % ((var_g + ev) / 2, 5 / 12))
    print()
    print("eigenvalue at s = 0 (should be 1): %.12f" % top_eigenvalue(0.0, 0.1, 10))
    print("log eigenvalue: the value on the same grid at s = 0 is subtracted")
    base = log(top_eigenvalue(0.0, 0.1, 10))
    print("%8s %8s %8s %14s %14s %12s %10s" % ("d", "s", "r", "log eigenvalue", "formula", "difference", "diff/s^3"))
    for d in (10, 20, 40, 80, 160, 320):
        s = 2.0 / d
        r = 1.0 / d
        lam = top_eigenvalue(s, r, d)
        el = (1 - 2.0 / d) * r / (2 * (1 + r))
        formula = -s / 2 - s * el + 5 * s * s / 24
        diff = log(lam) - base - formula
        print("%8d %8.5f %8.5f %14.10f %14.10f %12.3e %10.4f" % (d, s, r, log(lam) - base, formula, diff, diff / s ** 3))


if __name__ == "__main__":
    main()
