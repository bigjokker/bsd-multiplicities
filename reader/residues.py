"""Finite checks for Sections 16-18. Standard library, Python 3.10+.
The graph calculation predicts Selmer groups by the proof, not by local search.
Use --csv to emit the complete list of quartic witnesses to standard output.
"""
import csv
import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from verify import cubic, factors, prime


def family(primes):
    """Return the distinguished prime and the others, or None outside the family."""
    if len(set(primes)) != len(primes) or prod(primes) % 8 != 3:
        return None
    special = [p for p in primes if p % 12 == 7 and p % 5 in (2, 3)]
    others = [p for p in primes if p % 12 == 1 and p % 5 in (1, 4)]
    if len(special) != 1 or len(others) + 1 != len(primes):
        return None
    return special[0], sorted(others)


def graph(p, qs):
    """Return the edges and the two squareclass subgroups as positive representatives."""
    vertices = [p] + list(qs)
    assert family(vertices) == (p, sorted(qs)) and all(prime(r) for r in vertices)
    edges = []
    for r, s in combinations(vertices, 2):
        nonsquare = pow(s, (r-1)//2, r) == r-1
        assert nonsquare == (pow(r, (s-1)//2, s) == s-1)
        if nonsquare:
            edges.append((r, s))
    group = []
    for j in range(len(qs)+1):
        for part in combinations(qs, j):
            counts = Counter()
            for r, s in edges:
                if (r in part) != (s in part):
                    counts.update([r, s])
            if all(n % 2 == 0 for n in counts.values()):
                group.append(prod(part))
    group.sort()
    kernel = [m for m in group if m % 8 == 1]
    assert len(group) in (len(kernel), 2*len(kernel))
    return edges, group, kernel


def selmer(p, qs):
    D = 3*p*prod(qs)
    _, group, kernel = graph(p, qs)

    def extend(S, a):
        # m divides D, hence D*m represents the same squareclass as D/m.
        return sorted(S + [a//m for m in S])

    forward = [extend(kernel, -D), extend(group, D), kernel, kernel, group, extend(kernel, D)]
    reverse = [len(s)*k for s, k in zip(forward, (2, 2, 8, 8, 8, 8), strict=True)]
    return forward, reverse


def dyadic(a, b, n):
    # D=1, d=5. Test both primitive charts for a square modulo n.
    sq = {t*t % n for t in range(n)}
    end = b*pow(5, -1, n) % n
    return any(((u*i*i+a)*i*i+v) % n in sq
               for u, v in ((5, end), (end, 5)) for i in range(n))


def finite_tests():
    from degree16 import COEF, ARROWS, sieve
    expected = [[-129, -1, 1, 129], [1, 129], [1, 129], [1, 129], [1], [1, 129]]
    for j, (_, target, _) in enumerate(ARROWS):
        a, b = COEF[target]
        assert sieve(target, 129, [27, 5]) == expected[j]
        assert isqrt(b)**2 == b
        # Both -A +/- 2 sqrt(B) are units times products of -1,3,5 and squares.
        for sign in (-1, 1):
            terms = factors(-a+sign*2*isqrt(b))
            assert set(terms) <= {2, 3, 5} and terms.get(2, 0) % 2 == 0
        n = 512 if target == 'Rl' else 32
        if target in ('R', 'Rm'):
            x = 1 if target == 'R' else 2
            value = 5*x**4 + a*x*x + b*pow(5, -1, 128)
            assert (value % 8 == 1) if target == 'R' else (value % 128 == 16)
            assert dyadic(a, b, n)
        else:
            assert not dyadic(a, b, n)
    assert selmer(7, [61])[0] == [[-1281, 1], [1, 1281], [1], [1], [1], [1, 1281]]
    assert graph(7, [109])[1:] == ([1, 109], [1])
    assert graph(67, [241])[1:] == ([1, 241], [1, 241])
    assert graph(7, [61, 769]) == ([(7, 61), (7, 769), (61, 769)], [1], [1])


def quartics():
    for t in range(4, 10001):
        a, b = 4*t*t-16*t+1, 4*t*t+16*t+1
        assert gcd(a, b) == 1 and a*b == 1-248*t*t+16*t**4
        exponents = factors(a) | factors(b)
        ds = sorted(p for p, e in exponents.items() if e % 2)
        if 3 not in ds:
            continue
        ds.remove(3)
        spec = family(ds)
        if spec is None:
            continue
        p, qs = spec
        edges, group, _ = graph(p, qs)
        if len(group) != 1:
            continue
        D = 3*prod(ds)
        w = prod(p0**(e//2) for p0, e in exponents.items())
        assert D*w*w == a*b
        x, y = Fraction(D, t*t), Fraction(D*D*w, t**3)
        assert cubic((-248*D, 16*D*D, 0), x) == y*y
        yield t, w, D, p, qs, edges


def main():
    finite_tests()
    rows = list(quartics())
    ds = {e[2] for e in rows}
    assert len(ds) == len(rows) == 308
    by_size = Counter(1+len(row[4]) for row in rows)
    assert by_size == {1: 1, 2: 119, 3: 149, 4: 36, 5: 3}
    path_ds = {row[0] for row in json.loads((ROOT/'points.json').read_text())}
    assert len(path_ds) == 15 and ds & path_ds == {129, 1281, 985089}
    assert len(ds | path_ds) == 320
    if sys.argv[1:] == ['--csv']:
        writer = csv.writer(sys.stdout, lineterminator='\n')
        writer.writerow(['t', 'w', 'D', 'p', 'other_primes', 'edges'])
        for t, w, D, p, qs, edges in rows:
            writer.writerow([t, w, D, p, ' '.join(map(str, qs)),
                             ' '.join(f'{a}-{b}' for a, b in edges)])
    else:
        assert not sys.argv[1:]
        print('PASS: fixed congruences, dyadic classes, four graph controls')
        print('Quartic witnesses by number of vertices', sorted(by_size.items()))
        print('PASS: 308 quartic twists, 15 path twists, 3 in common, 320 distinct')


if __name__ == '__main__':
    main()
