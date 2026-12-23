"""Check of the numerical condition used in the healthy cut bound.

Weights of the polymers (seed, radius j), in the notation of the paper:
    w_1 = s/(1+r),
    w_j = Cat(j-1) r^(j-1) (1+r+s)/(1+r)^(2j-1)   (j >= 2),
with r = d/(lambda (d-2)^2), x = 1/(lambda (d-2)), s = 2 lambda x (1-x).
The condition is  S(a) = sum_{j>=1} 3 (1+j) w_j e^{a j} <= a  with a = 0.65.

The sum over j >= J is bounded by a geometric series: Cat(j-1) <= 4^(j-1) and
(1+r+s) <= (1+r)^3, so the j-th term is at most 3 (1+j) (4 r)^(j-1) e^{a j}.
"""
from fractions import Fraction
from math import comb, exp


def weights_sum(d, lam, a, J=60):
    x = 1.0 / (lam * (d - 2))
    r = d / (lam * (d - 2) ** 2)
    s = 2 * lam * x * (1 - x)
    total = 3 * 2 * (s / (1 + r)) * exp(a)
    for j in range(2, J):
        cat = comb(2 * (j - 1), j - 1) // j
        w = cat * r ** (j - 1) * (1 + r + s) / (1 + r) ** (2 * j - 1)
        total += 3 * (1 + j) * w * exp(a * j)
    # tail j >= J
    q = 4 * r * exp(a)
    assert q < 0.5
    tail = 3 * exp(a) * q ** (J - 1) * ((1 + J) / (1 - q) + q / (1 - q) ** 2)
    return total + tail, r, s


def main():
    a = 0.65
    lines = []
    worst = 0.0
    for d in [100, 101, 110, 150, 200, 500, 1000, 10 ** 4, 10 ** 6]:
        # r and s are largest at the smallest admissible rate; scan a range
        best = 0.0
        for k in range(0, 2001):
            lam = (1 - 2.0 / d) + k * (3.0 / 2000)
            val, r, s = weights_sum(d, lam, a)
            best = max(best, val)
        val0, r0, s0 = weights_sum(d, 1 - 2.0 / d, a)
        lines.append("d=%8d  r(1-2/d)=%.6f  s(1-2/d)=%.6f  S at 1-2/d=%.6f  max over [1-2/d, 4-2/d]=%.6f"
                     % (d, r0, s0, val0, best))
        worst = max(worst, best)
    # the bound used in the text: r <= d^2/(d-2)^3, s <= 2/(d-2), w_1 <= s, w_j <= Cat(j-1) r^(j-1)
    d = 100
    r = Fraction(d * d, (d - 2) ** 3)
    s = Fraction(2, d - 2)
    tot = 6 * float(s) * exp(a)
    for j in range(2, 60):
        cat = comb(2 * (j - 1), j - 1) // j
        tot += 3 * (1 + j) * cat * float(r) ** (j - 1) * exp(a * j)
    q = 4 * float(r) * exp(a)
    tot += 3 * exp(a) * q ** 59 * (61 / (1 - q) + q / (1 - q) ** 2)
    lines.append("bound of the text at d=100: r<=%.6f, s<=%.6f, S<=%.6f, a=%.2f" % (float(r), float(s), tot, a))
    lines.append("condition S <= a: %s" % (tot <= a and worst <= a))
    out = "\n".join(lines)
    print(out)
    return out


if __name__ == "__main__":
    import sys
    out = main()
    if len(sys.argv) > 1:
        open(sys.argv[1], "w", encoding="utf-8").write(out + "\n")
