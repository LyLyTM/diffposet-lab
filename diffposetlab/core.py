"""Rank growth in differential posets: exact experiments.

Motivated by the abstract of arXiv:2612.38670 (Nazir--Shah), which states
that for an r-differential poset with rank sizes p_n,

    Delta^k p_n >= r^d / (2^d d!) * C(n-d-1, d-1)
    for 0 <= k <= r, d >= 1, n >= 2d,

where Delta is the backward difference Delta p_n = p_n - p_{n-1}.
Only the abstract was read; the proof is not reproduced here.  This module
builds the classical examples exactly (Young's lattice Y, the Fibonacci
lattices Z(r) by Stanley's reflection construction, and products), checks
the operator identity D U - U D = r I on finite truncations, measures how
slack the stated bound is on those examples, probes what breaks when the
hypotheses are weakened (k > r, diagonal-only condition), and enumerates
all one-rank extensions of small truncations.

Everything is exact integer / Fraction arithmetic, standard library only.
A layered poset is represented as a list of ranks; each rank is a list of
frozensets of indices into the previous rank (the lower covers).
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, factorial


# --------------------------------------------------------------------------
# Rank-size sequences
# --------------------------------------------------------------------------

def partition_numbers(n_max):
    """p(0..n_max) by the coin-change DP."""
    p = [0] * (n_max + 1)
    p[0] = 1
    for coin in range(1, n_max + 1):
        for s in range(coin, n_max + 1):
            p[s] += p[s - coin]
    return p


def fibonacci_rank_sizes(r, n_max):
    """Rank sizes of Z(r): p_0=1, p_1=r, p_{n+1} = r p_n + p_{n-1}."""
    p = [0] * (n_max + 1)
    p[0] = 1
    if n_max >= 1:
        p[1] = r
    for n in range(2, n_max + 1):
        p[n] = r * p[n - 1] + p[n - 2]
    return p


def convolve(a, b, n_max):
    return [sum(a[i] * b[n - i] for i in range(n + 1))
            for n in range(n_max + 1)]


def family_rank_sizes(name, n_max):
    """(rank sizes, r) for the named product of Y's and Z(r)'s.

    Names are tuples like ('Y',), ('Z', 2), ('Y', 'Y'), ('Y', ('Z', 1)).
    A bare string 'Y' means Young's lattice; ('Z', r) is Z(r).
    """
    if name == 'Y':
        return partition_numbers(n_max), 1
    if isinstance(name, tuple) and len(name) == 2 and name[0] == 'Z':
        return fibonacci_rank_sizes(name[1], n_max), name[1]
    sizes, r = [1] + [0] * n_max, 0
    for factor in name:
        f_sizes, f_r = family_rank_sizes(factor, n_max)
        sizes = convolve(sizes, f_sizes, n_max)
        r += f_r
    return sizes, r


def backward_differences(p, k):
    """Delta^k p_n for n=0..len(p)-1, with p_n = 0 for n < 0."""
    a = list(p)
    for _ in range(k):
        a = [a[i] - (a[i - 1] if i else 0) for i in range(len(a))]
    return a


def stated_bound(r, d, n):
    """r^d/(2^d d!) * C(n-d-1, d-1) as an exact Fraction (n >= 2d)."""
    return Fraction(r ** d, 2 ** d * factorial(d)) * comb(n - d - 1, d - 1)


def bound_slack(p, r, k, d, n_max):
    """(min ratio Delta^k p_n / bound, argmin n, violations) over 2d<=n<=n_max."""
    diff = backward_differences(p, k)
    best, argmin, violations = None, None, 0
    for n in range(2 * d, n_max + 1):
        bound = stated_bound(r, d, n)
        if diff[n] < bound:
            violations += 1
        ratio = Fraction(diff[n], 1) / bound
        if best is None or ratio < best:
            best, argmin = ratio, n
    return best, argmin, violations


# --------------------------------------------------------------------------
# Layered posets: Y, Z(r), products, and weakened variants
# --------------------------------------------------------------------------

def partitions_of(n):
    out = []

    def gen(rem, max_part, cur):
        if rem == 0:
            out.append(tuple(cur))
            return
        for v in range(min(max_part, rem), 0, -1):
            gen(rem - v, v, cur + [v])

    if n == 0:
        return [()]
    gen(n, n, [])
    return out


def young_layers(n_max):
    """Young's lattice truncated at rank n_max (add-a-box covers)."""
    ranks = [partitions_of(n) for n in range(n_max + 1)]
    layers = [[frozenset()]]
    for n in range(1, n_max + 1):
        prev = {p: i for i, p in enumerate(ranks[n - 1])}
        layer = []
        for p in ranks[n]:
            downs = set()
            for i in range(len(p)):
                q = list(p)
                q[i] -= 1
                q = tuple(x for x in q if x > 0)
                if q == tuple(sorted(q, reverse=True)) and q in prev:
                    downs.add(prev[q])
            layer.append(frozenset(downs))
        layers.append(layer)
    return layers


def fibonacci_layers(r, n_max):
    """Z(r) by reflection: rank n+1 = reflected copy of rank n-1
    (x-hat covers exactly the upper covers of x) plus r singletons
    over each element of rank n."""
    layers = [[frozenset()]]
    if n_max >= 1:
        layers.append([frozenset({0}) for _ in range(r)])
    for n in range(2, n_max + 1):
        prev, prev2 = layers[n - 1], layers[n - 2]
        layer = [frozenset(j for j, s in enumerate(prev) if x in s)
                 for x in range(len(prev2))]
        for y in range(len(prev)):
            layer.extend([frozenset({y})] * r)
        layers.append(layer)
    return layers


def product_layers(a, b):
    """Product of two layered posets (rank adds; covers move one factor)."""
    n_max = min(len(a), len(b)) - 1
    # elements of rank n: (i, x, y) with x in a[i], y in b[n-i]
    ranks = []
    for n in range(n_max + 1):
        ranks.append([(i, x, y) for i in range(n + 1)
                      for x in range(len(a[i]))
                      for y in range(len(b[n - i]))])
    layers = [[frozenset()]]
    for n in range(1, n_max + 1):
        prev_index = {e: j for j, e in enumerate(ranks[n - 1])}
        layer = []
        for (i, x, y) in ranks[n]:
            downs = set()
            if i >= 1:
                for x2 in a[i][x]:
                    downs.add(prev_index[(i - 1, x2, y)])
            if n - i >= 1:
                for y2 in b[n - i][y]:
                    downs.add(prev_index[(i, x, y2)])
            layer.append(frozenset(downs))
        layers.append(layer)
    return layers


def strict_partition_layers(n_max):
    """Partitions into distinct parts, cover = add a box keeping parts
    distinct.  NOT differential; used as a control."""
    ranks = []
    for n in range(n_max + 1):
        ranks.append([p for p in partitions_of(n)
                       if len(set(p)) == len(p)])
    layers = [[frozenset()]]
    for n in range(1, n_max + 1):
        prev = {p: i for i, p in enumerate(ranks[n - 1])}
        layer = []
        for p in ranks[n]:
            downs = set()
            for i in range(len(p)):
                q = list(p)
                q[i] -= 1
                q = tuple(x for x in q if x > 0)
                if q in prev:
                    downs.add(prev[q])
            layer.append(frozenset(downs))
        layers.append(layer)
    return layers


def complete_bipartite_layers(sizes):
    """Layers of the given sizes with every element covering every element
    of the previous rank.  Diagonal condition holds iff
    sizes[n+1] - sizes[n-1] = r; off-diagonal entries equal the same r."""
    layers = [[frozenset()]]
    for n in range(1, len(sizes)):
        layers.append([frozenset(range(sizes[n - 1]))
                       for _ in range(sizes[n])])
    return layers


def du_minus_ud(layers, n):
    """Matrix (as dict) of D U - U D on rank n: entry (x, y) =
    #common upper covers - #common lower covers."""
    ups = [set() for _ in layers[n]]
    for j, s in enumerate(layers[n + 1]):
        for i in s:
            ups[i].add(j)
    return {(x, y): len(ups[x] & ups[y]) - len(layers[n][x] & layers[n][y])
            for x in range(len(layers[n]))
            for y in range(len(layers[n]))}


def is_r_differential(layers, r):
    """Check D U - U D = r I on every rank that has a rank above it."""
    for n in range(len(layers) - 1):
        mat = du_minus_ud(layers, n)
        for (x, y), v in mat.items():
            if v != (r if x == y else 0):
                return False
    return True


def chain_counts(layers):
    """e(x) = number of saturated chains from rank 0, per rank."""
    e = [1]
    out = [e]
    for n in range(1, len(layers)):
        e = [sum(e[i] for i in s) for s in layers[n]]
        out.append(e)
    return out


def down_degree_profile(layers, n):
    return Counter(len(s) for s in layers[n])


# --------------------------------------------------------------------------
# One-rank extensions of a truncation
# --------------------------------------------------------------------------

def extensions(layers, r):
    """All multisets of nonempty down-sets for a new rank n+1 such that
    D U - U D = r I holds on rank n (n = top rank of `layers`).

    The conditions are: each x in rank n is covered by exactly
    downdeg(x) + r new elements, and each pair x<y is jointly covered
    by exactly #common lower covers of x, y new elements.  Backtracking
    over subsets in nondecreasing order with pair-capacity forward
    checking.  Returns a list of tuples of frozensets.
    """
    n = len(layers) - 1
    m = len(layers[n])
    need_diag = [len(layers[n][x]) + r for x in range(m)]
    need_pair = {(x, y): len(layers[n][x] & layers[n][y])
                 for x in range(m) for y in range(x + 1, m)}
    subsets = [frozenset(c) for size in range(1, m + 1)
               for c in combinations(range(m), size)]
    subsets.sort(key=lambda s: (len(s), sorted(s)))
    diag = [0] * m
    pair = {k: 0 for k in need_pair}
    sols = []

    def feasible():
        # A pair still needing joint covers needs both endpoints
        # to still have diagonal room.
        for (x, y), need in need_pair.items():
            if pair[(x, y)] < need and (diag[x] >= need_diag[x]
                                        or diag[y] >= need_diag[y]):
                return False
        return True

    def rec(start, chosen):
        if diag == need_diag:
            if all(pair[k] == need_pair[k] for k in pair):
                sols.append(tuple(chosen))
            return
        if not feasible():
            return
        for idx in range(start, len(subsets)):
            s = subsets[idx]
            if any(diag[i] + 1 > need_diag[i] for i in s):
                continue
            pairs_s = list(combinations(sorted(s), 2))
            if any(pair[k] + 1 > need_pair[k] for k in pairs_s):
                continue
            for i in s:
                diag[i] += 1
            for k in pairs_s:
                pair[k] += 1
            chosen.append(s)
            rec(idx, chosen)
            chosen.pop()
            for i in s:
                diag[i] -= 1
            for k in pairs_s:
                pair[k] -= 1

    rec(0, [])
    return sols


def truncation_tree(r, max_rank):
    """All truncations built rank by rank from a single point, as a list
    per rank of layer-lists.  Truncations are counted as built (elements
    of a rank are distinguishable only through their down-sets, and the
    extension enumeration already quotients by permuting the new rank;
    different histories that yield isomorphic truncations are counted
    separately unless they are literally identical)."""
    frontier = [[[frozenset()]]]
    levels = [frontier]
    for _ in range(max_rank):
        nxt = []
        seen = set()
        for layers in frontier:
            for ext in extensions(layers, r):
                new = layers + [list(ext)]
                key = tuple(tuple(sorted(tuple(sorted(s)) for s in layer))
                            for layer in new)
                if key not in seen:
                    seen.add(key)
                    nxt.append(new)
        frontier = nxt
        levels.append(frontier)
    return levels
