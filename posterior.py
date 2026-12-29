"""Uncapped finite-cell check, with all upsets on three support bits."""
from fractions import Fraction as Q
from itertools import product
from math import prod

# Exponents are exact, with no tail lumped into the cells below.
p = (2, 3, 5)
theta = (Q(1, 10), Q(1, 7), Q(1, 9))
states = list(product(range(4), repeat=3))
choices = list(product((0, 1), repeat=3))


def mass(x):
    return prod(Q(prime - 1, prime ** (e + 1)) for prime, e in zip(p, x))


def support(x):
    return sum(1 << j for j in range(3) if x[j])


def upsets():
    for code in range(256):
        G = {j for j in range(8) if code & (1 << j)}
        if all((j | k) in G for j in G for k in range(8)):
            yield G


def verify():
    families = list(upsets())
    assert len(families) == 20
    tests = 0
    for y in states:
        weights = {}
        for a in choices:
            before = tuple(k - t for k, t in zip(y, a))
            if min(before) < 0:
                continue
            w = prod(t if bit else 1 - t for bit, t in zip(a, theta))
            weights[before] = mass(before) * w
        norm = sum(weights.values())
        assert norm == mass(y) * prod(1 - t + t * q * (e > 0)
                                     for q, e, t in zip(p, y, theta))
        for j in range(3):
            if y[j] == 1:
                supplied = sum(w for v, w in weights.items() if not v[j])
                num = theta[j] * p[j]
                assert supplied == norm * num / (1 - theta[j] + num)
        mask = support(y)
        for G in families:
            if mask not in G:
                continue
            keep = sum(w for v, w in weights.items() if support(v) in G)
            bound = prod((1 - t) / (1 - t + t * q)
                         for j, (t, q) in enumerate(zip(theta, p))
                         if y[j] == 1 and mask - (1 << j) not in G)
            assert keep <= norm * bound
            tests += 1
    print("uncapped: atoms =", len(states), "upsets =", len(families),
          "conditional bounds =", tests)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without the -O flag")
    verify()
