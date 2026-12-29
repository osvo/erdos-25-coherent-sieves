"""Exact checks of random prime augmentation and pivotal blocks.

Exponent 2 represents an entire geometric upper tail. Eligibility requires
exponent exactly one. Equation (5) is constant on each capped cell because
it depends only on the support of the integer.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
from collections import defaultdict

BLOCKS = ((2, 3), (5, 7), (11, 13))
PRIMES = sum(BLOCKS, ())
POOLS = ((2, 3), (7,), (11, 13))
THETA = (Q(1, 5), Q(2, 7), Q(3, 11))
L = [sum((Q(1, p) for p in pool), Q(0)) for pool in POOLS]


def law():
    def atom(p, k):
        return Q(p - 1, p ** (k + 1)) if k < 2 else Q(1, p ** 2)
    mu = {}
    for exps in product(range(3), repeat=len(PRIMES)):
        n = prod(p ** k for p, k in zip(PRIMES, exps))
        mu[n] = prod(atom(p, k) for p, k in zip(PRIMES, exps))
    assert sum(mu.values()) == 1
    return mu


def part(n, i):
    return prod(p for p in BLOCKS[i] for k in (1, 2) if n % (p ** k) == 0)


def augmentation(mu):
    choices = [[(1, 1 - t)] + [(p, t / (p * norm)) for p in pool]
               for pool, t, norm in zip(POOLS, THETA, L)]
    rows = {tuple(v for v, _ in row): prod(a for _, a in row)
            for row in product(*choices)}
    assert sum(rows.values()) == 1
    supply = [defaultdict(Q) for _ in BLOCKS]
    total, joint = defaultdict(Q), defaultdict(Q)
    for n, prob in mu.items():
        for added, w in rows.items():
            y = n * prod(p for p in added if p > 1 and n % (p * p))
            mass = prob * w
            total[y] += mass
            for i, p in enumerate(added):
                if p > 1:
                    supply[i][y] += mass
            if all(p > 1 for p in added):
                joint[y] += mass
    assert total.keys() == mu.keys() and sum(total.values()) == 1
    posterior = 0
    for y, prob in mu.items():
        density = prod(1 - t + t * sum(y % p == 0 for p in pool) / norm
                       for t, pool, norm in zip(THETA, POOLS, L))
        assert total[y] == prob * density
        post = []
        for i, (t, norm) in enumerate(zip(THETA, L)):
            if part(y, i) in POOLS[i]:
                answer = (t / norm) / (1 - t + t / norm)
                assert supply[i][y] == answer * total[y]
                post.append(answer)
                posterior += 1
        if len(post) == len(BLOCKS):
            assert joint[y] == prod(post) * total[y]
    print("augmentation: atoms =", len(mu), "eligible posteriors =", posterior)


def pivots(mu):
    tests = 0
    generators = (2, 4, 6, 10, 15, 35, 55, 91)
    parts = {v: [part(v, i) for i in range(len(BLOCKS))] for v in mu}
    for mask in range(1 << len(generators)):
        chosen = [q for k, q in enumerate(generators) if mask >> k & 1]
        event = {n for n in mu if any(n % q == 0 for q in chosen)}
        prob = sum((mu[n] for n in event), Q(0))
        for i, primes in enumerate(BLOCKS):
            e = prod(1 - Q(1, p) for p in primes)
            occupied = sum((mu[n] for n in event if parts[n][i] > 1), Q(0))
            covariance = occupied - prob * (1 - e)
            pivotal = sum((mu[n] for n in event if n // parts[n][i] not in event), Q(0))
            eligible = sum((mu[n] for n in event if parts[n][i] in POOLS[i]
                            and n // parts[n][i] not in event), Q(0))
            assert e * eligible <= e * pivotal == covariance
            tests += 1
    print("pivotal covariance identities =", tests)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without the -O flag")
    measure = law()
    augmentation(measure)
    pivots(measure)
