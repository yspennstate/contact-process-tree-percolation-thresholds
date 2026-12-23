"""Exact checks of the recursions for the large-degree coefficients.

U_n      : n U_n = 2(1+v) U_{n-1} + (2+v) sum_{i=1}^{n-2} U_i U_{n-1-i},  U_0 = 1, U_1 = v
T^{L,R}_n: n T^{L,R}_n = (1+v+L) T^{0,R}_{n-1} + (1+v+R) T^{L,0}_{n-1}
                         + (2+v) sum_{j=1}^{n-2} T^{L,0}_j T^{0,R}_{n-1-j},
           T^{L,R}_0 = 1, T^{L,R}_1 = v+L+R

Claims checked with rational arithmetic for several v:
  (a) U_n = [z^n] ( 2/(2+v-v e^{2z}) - 1 )
  (b) T^{0,0}_n = U_n,  T^{1,0}_n = [z^n] 2 e^z/(2+v-v e^{2z}),  T^{1,1}_n = (1+2/v) U_n
  (c) for v = 0:  T^{0,0}_n = 0,  T^{1,0}_n = 1/n!,  T^{1,1}_n = 2^n/n!
  (d) the radius of convergence (1/2) log(1+2/v) is below 1 exactly when
      alpha = 1+v > coth(1)
"""
from fractions import Fraction as Fr
from math import factorial, log, cosh, sinh

NMAX = 24


def u_numbers(v):
    U = [Fr(1), Fr(v)]
    for n in range(2, NMAX + 1):
        s = 2 * (1 + v) * U[n - 1] + (2 + v) * sum(U[i] * U[n - 1 - i] for i in range(1, n - 1))
        U.append(s / n)
    return U


def t_numbers(v):
    T = {}
    for L in (0, 1):
        for R in (0, 1):
            T[L, R] = [Fr(1), Fr(v) + L + R]
    for n in range(2, NMAX + 1):
        new = {}
        for L in (0, 1):
            for R in (0, 1):
                s = (1 + v + L) * T[0, R][n - 1] + (1 + v + R) * T[L, 0][n - 1]
                s += (2 + v) * sum(T[L, 0][j] * T[0, R][n - 1 - j] for j in range(1, n - 1))
                new[L, R] = s / n
        for key in new:
            T[key].append(new[key])
    return T


def series_inverse(a):
    """coefficients of 1/a(z) for a power series with a[0] != 0"""
    b = [1 / a[0]]
    for n in range(1, len(a)):
        b.append(-sum(a[k] * b[n - k] for k in range(1, n + 1)) / a[0])
    return b


def series_product(a, b):
    return [sum(a[k] * b[n - k] for k in range(n + 1)) for n in range(len(a))]


def main():
    ok = True
    for v in (Fr(1, 5), Fr(1, 4), Fr(313, 1000), Fr(1, 2), Fr(1), Fr(3)):
        U = u_numbers(v)
        T = t_numbers(v)
        exp2 = [Fr(2 ** n, factorial(n)) for n in range(NMAX + 1)]
        exp1 = [Fr(1, factorial(n)) for n in range(NMAX + 1)]
        den = [-v * c for c in exp2]
        den[0] += 2 + v
        inv = series_inverse(den)
        closed_f = [2 * c for c in inv]
        closed_f[0] -= 1
        closed_y = series_product([2 * c for c in exp1], inv)
        a = all(U[n] == closed_f[n] for n in range(1, NMAX + 1))
        b0 = all(T[0, 0][n] == U[n] for n in range(NMAX + 1))
        b1 = all(T[1, 0][n] == closed_y[n] for n in range(1, NMAX + 1))
        b2 = all(T[1, 1][n] == (1 + 2 / v) * U[n] for n in range(1, NMAX + 1))
        b3 = all(T[0, 1][n] == T[1, 0][n] for n in range(NMAX + 1))
        ok = ok and a and b0 and b1 and b2 and b3
        zstar = 0.5 * log(1 + 2 / float(v))
        print("v = %-9s closed form of U: %s   T00 = U: %s   T10 closed form: %s   "
              "T11 = (1+2/v)U: %s   T01 = T10: %s   z_* = %.6f"
              % (v, a, b0, b1, b2, b3, zstar))
    T = t_numbers(Fr(0))
    c0 = all(T[0, 0][n] == 0 for n in range(1, NMAX + 1))
    c1 = all(T[1, 0][n] == Fr(1, factorial(n)) for n in range(1, NMAX + 1))
    c2 = all(T[1, 1][n] == Fr(2 ** n, factorial(n)) for n in range(1, NMAX + 1))
    ok = ok and c0 and c1 and c2
    print("v = 0:  T00 = 0: %s   T10 = 1/n!: %s   T11 = 2^n/n!: %s" % (c0, c1, c2))
    coth1 = cosh(1.0) / sinh(1.0)
    print("coth(1) = %.12f,  1 + 2/(e^2-1) = %.12f" % (coth1, 1 + 2 / (sinh(1.0) * 2 * (cosh(1.0) + sinh(1.0)))))
    for alpha in (1.25, 1.30, coth1, 1.32, 1.40):
        v = alpha - 1
        print("alpha = %.6f   z_* = %.6f" % (alpha, 0.5 * log(1 + 2 / v)))
    print("all exact checks passed:", ok)


if __name__ == "__main__":
    main()
