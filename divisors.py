"""Exact finite checks for the maximal divisor and the deletion comparison.

Only Python's standard library is used. No finite range is used in the proof
of a limiting statement. The small nested cutoffs in check_transfers are for
the divisibility identities only, not for the sieve estimates.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import lcm, prod


def divisors(n):
    """All positive divisors of a positive integer."""
    d = 1
    while d * d <= n:
        if n % d == 0:
            yield d
            if d != n // d:
                yield n // d
        d += 1


def density(moduli):
    """Exact periodic density by inclusion-exclusion, for one common center."""
    m = sorted(set(moduli))
    return sum(((-1) ** (k + 1) * Q(1, lcm(*subset))
                for k in range(1, len(m) + 1)
                for subset in combinations(m, k)), Q(0))


def smooth(n, bound):
    if n <= 0:
        raise ValueError("positive argument required")
    ans = 1
    for p in range(2, bound + 1):
        # After stripping smaller primes, composite p never divides n.
        while n % p == 0:
            ans *= p
            n //= p
    return ans


def block_part(n, low, high):
    return smooth(n, high) // smooth(n, low)


def check_transfers():
    # Both signs of n-b, shifts with a zero difference, and several old sets.
    cases = ((1,), (2, 3, 4, 5), (4, 6, 9, 12), (5, 8, 11, 13),
             (6, 10, 15, 21, 35), (9, 16, 20, 25, 27), (17, 19, 23))
    cuts = (31, 13, 7, 3, 2)
    counts = Counter()
    for mods in cases:
        period = lcm(*mods)
        if period <= 200_000:
            assert density(mods) == Q(sum(any(t % q == 0 for q in mods)
                                           for t in range(period)), period)
            counts["periods"] += 1
        for b in (-1131, -25, -1, 0, 1, 49, 120, 900, 6007):
            for n in range(1, 361):
                z = abs(n - b)
                hit = [q for q in mods if q <= n and z % q == 0]
                if not hit:
                    continue
                choices = (divisors(z) if z else range(1, n + 1))
                m = max(d for d in choices if d <= n and
                        any(d % q == 0 for q in hit))
                assert z % m == 0 and m <= n
                # Test all possible multipliers, including composite ones.
                assert all(z % (m * d) for d in range(2, n // m + 1))
                counts["maximal"] += 1
                if z == 0:
                    assert n < 2 * m
                    counts["zero"] += 1
                    continue
                ys = []
                for i, (high, low) in enumerate(zip(cuts, cuts[1:])):
                    B = m // smooth(m, high)
                    d = smooth(z, low)
                    y = B * d
                    assert z % y == 0 and smooth(z // y, low) == 1
                    assert y % (m // block_part(m, low, high)) == 0
                    for k, prev in enumerate(ys):
                        chunk = block_part(y, cuts[k + 1], cuts[k])
                        assert chunk == block_part(m, cuts[k + 1], cuts[k])
                        assert prev % (y // chunk) == 0
                        counts["comparisons"] += 1
                    for P in range(1, low + 1):
                        if not any(q <= P and z % q == 0 for q in mods):
                            assert all(y % q for q in mods if q <= P)
                            counts["old_tests"] += 1
                    ys.append(y)
    return dict(sorted(counts.items()))


def finite_example():
    # A family with a general coherent center, evaluated two different ways.
    mods = (6, 10, 15, 21, 35, 49)
    b = 283
    X = 500
    direct = {n for n in range(1, X + 1)
              if any(q <= n and (n - b) % q == 0 for q in mods)}
    enumerated = set()
    for q in mods:
        enumerated.update(range(q + b % q, X + 1, q))
    assert direct == enumerated
    H = sum((Q(1, n) for n in range(1, X + 1)), Q(0))
    w = sum((Q(1, n) for n in direct), Q(0)) / H
    print("example: periodic =", density(mods), "hits =", len(direct),
          "harmonic (rounded) =", format(float(w), ".10f"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without the -O flag")
    print("divisibility:", check_transfers())
    finite_example()
