"""Bernoulli site percolation on the d-regular tree, with the vertices that have
three infinite arms removed.

t      = probability that a given neighbour starts an infinite open path away from the root,
         the positive root of t = p (1 - (1-t)^(d-1))
theta  = p (1 - (1-t)^d)            percolation probability
delta  = p P(Bin(d,t) >= 3)         density of the removed vertices

Claim: delta/theta^3 -> (d-1)^3 (d-2)/(6 d^2) as p decreases to 1/(d-1).
"""


def arm_probability(p, d):
    lo, hi = 1e-18, 1.0
    f = lambda t: p * (1 - (1 - t) ** (d - 1)) - t
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def main():
    for d in (3, 4, 5, 8):
        limit = (d - 1) ** 3 * (d - 2) / (6.0 * d * d)
        print("d = %d   claimed limit of delta/theta^3 = %.6f" % (d, limit))
        for eps in (1e-1, 1e-2, 1e-3, 1e-4):
            p = (1 + eps) / (d - 1)
            t = arm_probability(p, d)
            theta = p * (1 - (1 - t) ** d)
            none = (1 - t) ** d
            one = d * t * (1 - t) ** (d - 1)
            two = d * (d - 1) / 2 * t * t * (1 - t) ** (d - 2)
            delta = p * (1 - none - one - two)
            print("   p (d-1) - 1 = %.0e   t = %.6e   theta = %.6e   delta/theta^3 = %.6f"
                  % (eps, t, theta, delta / theta ** 3))


if __name__ == "__main__":
    main()
