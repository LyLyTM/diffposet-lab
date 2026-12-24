"""Benchmark / report tables for diffposet-lab.  Run: python3 -m benchmarks.bench"""
import math
import time
from collections import Counter

from diffposetlab.core import (
    backward_differences, bound_slack, chain_counts,
    complete_bipartite_layers, down_degree_profile, du_minus_ud, extensions,
    family_rank_sizes, fibonacci_layers, is_r_differential,
    partition_numbers, product_layers, stated_bound, strict_partition_layers,
    truncation_tree, young_layers,
)

FAMILIES = ['Y', ('Z', 1), ('Z', 2), ('Z', 3), ('Y', 'Y'),
            ('Y', ('Z', 1)), (('Z', 1), ('Z', 1)), ('Y', 'Y', 'Y')]


def label(name):
    if name == 'Y':
        return 'Y'
    if isinstance(name, tuple) and len(name) == 2 and name[0] == 'Z':
        return f'Z({name[1]})'
    return 'x'.join(label(f) for f in name)


def main():
    t0 = time.time()

    print('== 1. Rank sizes p_n (n=0..12) ==')
    for name in FAMILIES:
        p, r = family_rank_sizes(name, 12)
        print(f'{label(name):10s} r={r} {p}')

    print('\n== 2. Operator identity D U - U D = r I on truncations ==')
    cases = [('Y', young_layers(9), 1), ('Z(1)', fibonacci_layers(1, 10), 1),
             ('Z(2)', fibonacci_layers(2, 8), 2),
             ('Z(3)', fibonacci_layers(3, 7), 3),
             ('YxY', product_layers(young_layers(7), young_layers(7)), 2),
             ('YxZ(1)', product_layers(young_layers(7),
                                       fibonacci_layers(1, 7)), 2)]
    for name, layers, r in cases:
        e = chain_counts(layers)
        e2_ok = all(sum(x * x for x in e[n]) == r ** n * math.factorial(n)
                    for n in range(len(layers) - 1))
        print(f'{name:8s} ranks<= {len(layers) - 1}  DU-UD={r}I: '
              f'{is_r_differential(layers, r)}  sum e(x)^2 = r^n n!: {e2_ok}')

    print('\n== 3. Stated bound slack: min_n Delta^k p_n / bound, 2d<=n<=200 ==')
    for name in FAMILIES:
        p, r = family_rank_sizes(name, 200)
        for k in range(r + 1):
            cells = []
            for d in (1, 2, 3, 5, 8):
                best, arg, viol = bound_slack(p, r, k, d, 200)
                cells.append(f'd={d}: {float(best):.4g} @n={arg} (viol {viol})')
            print(f'{label(name):10s} k={k}  ' + '  '.join(cells))

    print('\n== 4. How small is the bound at the left endpoint n=2d? ==')
    for r in (1, 2, 3):
        print(f'r={r}: bound(2d) = ' +
              ', '.join(f'd={d}: {float(stated_bound(r, d, 2 * d)):.3g}'
                        for d in range(1, 9)))

    print('\n== 5. Beyond k=r: sign of Delta^k p_n ==')
    p = partition_numbers(600)
    for k in range(2, 7):
        d = backward_differences(p, k)
        neg = [n for n in range(601) if d[n] < 0]
        print(f'Y      Delta^{k}: negatives {len(neg)}, last at n={neg[-1]}, '
              f'min {min(d)}')
    for name in [('Y', 'Y'), ('Y', ('Z', 1)), (('Z', 1), ('Z', 1))]:
        p2, r = family_rank_sizes(name, 300)
        for k in (r + 1, r + 2):
            d = backward_differences(p2, k)
            neg = [n for n in range(301) if d[n] < 0]
            print(f'{label(name):10s} Delta^{k}: negatives {len(neg)} '
                  f'{neg[:8]}, min {min(d)}')
    z, _ = family_rank_sizes(('Z', 1), 60)
    for k in (2, 3, 4):
        d = backward_differences(z, k)
        print(f'Z(1)   Delta^{k} = F_{{n-{2 * k - 1}}} > 0 for n>={2 * k}: '
              f'{all(d[n] > 0 for n in range(2 * k, 61))}')

    print('\n== 6. Weakened hypotheses ==')
    sizes = [1, 1]
    for _ in range(12):
        sizes.append(sizes[-2] + 1)
    cb = complete_bipartite_layers(sizes)
    mat = du_minus_ud(cb, 5)
    print(f'complete-bipartite layers {sizes}: DU-UD diag {mat[(0, 0)]}, '
          f'off-diag {mat[(0, 1)]}; Delta^2 p_n = '
          f'{backward_differences(sizes, 2)[4:10]} (bound needs >= 0)')
    sp = strict_partition_layers(12)
    print(f'strict partitions sizes {[len(l) for l in sp]}')
    for n in range(3, 8):
        mat = du_minus_ud(sp, n)
        diag = Counter(mat[(x, x)] for x in range(len(sp[n])))
        off = {v for (x, y), v in mat.items() if x != y}
        print(f'  rank {n}: diag values {dict(diag)}, off-diag values {off}')

    print('\n== 7. One-rank extensions (r=1): count and new rank sizes ==')
    for name, layers in [('Y', young_layers(5)), ('Z(1)', fibonacci_layers(1, 5))]:
        for n in range(1, 6):
            sols = extensions(layers[:n + 1], 1)
            print(f'{name} rank {n} -> {n + 1}: {len(sols)} extensions, '
                  f'sizes {sorted(len(s) for s in sols)}')

    print('\n== 8. Truncation tree from one point (r=1) ==')
    levels = truncation_tree(1, 6)
    for i, frontier in enumerate(levels):
        seqs = Counter(tuple(len(l) for l in layers) for layers in frontier)
        print(f'rank {i}: {len(frontier)} truncations, size sequences '
              f'{dict(seqs)}')

    print('\n== 9. Down-degree profiles: Y vs Z(1) ==')
    y, z1 = young_layers(8), fibonacci_layers(1, 8)
    for n in range(9):
        print(f'rank {n}: Y {dict(sorted(down_degree_profile(y, n).items()))}  '
              f'Z(1) {dict(sorted(down_degree_profile(z1, n).items()))}')

    print('\n== 10. Growth diagnostics ==')
    p = partition_numbers(600)
    d1 = backward_differences(p, 1)
    for n in (50, 100, 200, 400, 600):
        print(f'Y n={n}: log p_n/n = {math.log(p[n]) / n:.4f}, '
              f'Delta p_n/p_n = {d1[n] / p[n]:.5f}, '
              f'(Delta p_n/p_n)*sqrt(n) = {d1[n] / p[n] * math.sqrt(n):.4f} '
              f'(pi/sqrt(6) = {math.pi / math.sqrt(6):.4f})')
    for r in (1, 2, 3):
        zr, _ = family_rank_sizes(('Z', r), 200)
        alpha = (r + math.sqrt(r * r + 4)) / 2
        print(f'Z({r}): log p_200/200 = {math.log(zr[200]) / 200:.5f}, '
              f'log alpha = {math.log(alpha):.5f}, '
              f'Delta p_200/p_200 = '
              f'{backward_differences(zr, 1)[200] / zr[200]:.5f}, '
              f'1 - 1/alpha = {1 - 1 / alpha:.5f}')

    print(f'\ntotal {time.time() - t0:.1f}s')


if __name__ == '__main__':
    main()
