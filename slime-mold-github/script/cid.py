"""Clustering information distance for small, unweighted trees.

Encode each internal split as a bit mask of numeric tip IDs. Complementary
masks describe the same unrooted split. Terminal edges carry no information
about differences between topologies and are omitted.
"""

import functools
import operator
from collections import Counter
from itertools import permutations, product
from math import factorial, log2

import numpy as np
from scipy.optimize import linear_sum_assignment


def prune(t, drop):
    if type(t) == int:
        return None if t in drop else t
    keep = tuple(x for x in (prune(v, drop) for v in t) if x is not None)
    return None if not keep else keep[0] if len(keep) == 1 else keep


def tips(t):
    return (t,) if type(t) == int else sum((tips(v) for v in t), ())


def nwk(t):
    return str(t).zfill(2) if type(t) == int else "(" + ",".join(map(nwk, t)) + ")"


def branchsets(t, d=None):
    if d is None:
        d = {}
    if type(t) == int:
        return (1 << d.get(t, t), [])
    children = [branchsets(x, d) for x in t]
    mask = sum(s for s, _ in children)
    return mask, [mask] + functools.reduce(operator.iadd, (a for _, a in children), [])


def edges(tree, d=None):
    mask, nodes = branchsets(tree, d)
    return sorted(
        {min(x, mask ^ x) for x in nodes if 1 < x.bit_count() < mask.bit_count() - 1}
    )


def ent(n, k):
    return -sum(t / n * log2(t / n) for t in (k, n - k) if t)


def mutual(n, a, b, k):
    # Four cells of the two-way split table. Empty cells contribute zero.
    return sum(
        x / n * log2((x * n) / (r * c))
        for x, r, c in (
            (k, a, b),
            (a - k, a, n - b),
            (b - k, n - a, b),
            (n - a - b + k, n - a, n - b),
        )
        if x
    )


def setup(h, c):
    """Cache mutual information for each possible host side, then match splits optimally."""
    names = sorted(tips(h))
    n = len(names)
    assert names == sorted(tips(c)) and len(set(names)) == n
    cs = edges(c)
    den = sum(ent(n, x.bit_count()) for x in (edges(h) + cs))
    matrix = np.zeros((1 << (max(names) + 1), len(cs)))
    for a in range(1, (1 << n) - 1):
        v = sum(1 << x for i, x in enumerate(names) if a >> i & 1)
        matrix[v] = [
            mutual(n, v.bit_count(), b.bit_count(), (v & b).bit_count()) for b in cs
        ]

    def score(rows):
        m = matrix[rows, :]
        i, j = linear_sum_assignment(m, maximize=True)
        return 1 - 2 * m[i, j].sum() / den

    return score


def compressed(group):
    names = sorted(tips(group))
    # Each labelled topology represents all its internal subtree rotations.
    states = Counter()
    for order in permutations(names):
        states[tuple(sorted(branchsets(group, dict(zip(names, order)))[1]))] += 1
    return states


def exact(h, c):
    """Count the inclusive lower tail under independent within-project relabelling."""
    calc = setup(h, c)
    obs = calc(edges(h))
    smaller = tied = total = 0
    left, right = map(compressed, h)
    # Both groups have >= 2 tips. Their root bipartitions are complementary.
    for (a, na), (b, nb) in product(left.items(), right.items()):
        v = calc(list(a + b[:-1]))
        count = na * nb
        total += count
        if v < obs - 1e-10:
            smaller += count
        elif abs(v - obs) <= 1e-10:
            tied += count
    assert total == factorial(len(tips(h[0]))) * factorial(len(tips(h[1])))
    return obs, smaller, tied, total, (smaller + tied) / total
