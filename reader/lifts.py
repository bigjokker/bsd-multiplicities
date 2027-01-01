"""Finite checks for Sections 19-21. Python 3.10+, no extra packages.
--csv writes all 491 admissible quartic records (including the 308 in quartics.csv).
"""
import csv
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path

if not __debug__:
    raise SystemExit('Enable assertions')
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from residues import family, graph
from verify import cubic, factors, order, prime


def forms(x, z):
    base, shift = x*x + 4*z*z, 16*x*z
    return base + shift, base - shift


def systems(p, qs):
    """Compute A x = v by matrix-vector multiplication, then compare kernel size."""
    _, group, kernel = graph(p, qs)
    matrix = []
    for r in qs:
        edges = [int(r != q and pow(q, (r-1)//2, r) == r-1) for q in qs]
        diagonal = (sum(edges) + int(pow(p, (r-1)//2, r) == r-1)) % 2
        edges[qs.index(r)] = diagonal
        matrix.append(edges)
    v = [int(q % 8 == 5) for q in qs]
    results = {}
    for x in product((0, 1), repeat=len(qs)):
        e = prod(q for q, b in zip(qs, x) if b)
        ax = [sum(a*b for a, b in zip(row, x)) % 2 for row in matrix]
        assert (e in group) == (not any(ax))
        results[e] = ax == v
    assert sum(results.values()) == (len(group) if group == kernel else 0)
    return results


def ramified(D, e, r):
    """Direct reduction of both equations at r | N, without the graph.
    One quadratic must vanish and the other must give a square unit.
    The vanishing quadratic has a simple root, so it lifts with that variable 0.
    """
    u, v = e, D//e
    if v % r == 0:
        u, v = v, u
        first = 1
    else:
        first = 0
    assert u % r == 0 and v % r
    sq = {v*i*i % r for i in range(1, r)}
    roots = []
    # Z=0 is impossible since the leading coefficients are 1.
    for x in range(r):
        f = forms(x, 1)
        if f[first] % r == 0:
            assert (2*x + (16 if first == 0 else -16)) % r
            assert f[1-first] % r
            roots.append(f[1-first] % r in sq)
    assert len(roots) == 2
    return any(roots)


def good_counts(D, e, r):
    """Count points for the split equations and the quartic independently."""
    assert (30*D) % r
    roots = Counter(i*i % r for i in range(r))
    a, b = pow(e, -1, r), pow(D//e, -1, r)
    c = pow(D, -1, r)
    both = quartic = 0
    for x, z in [(i, 1) for i in range(r)] + [(1, 0)]:
        f, g = forms(x, z)
        both += roots[f*a % r] * roots[g*b % r]
        quartic += roots[f*g*c % r]
    assert both == quartic > 0, (D, e, r, both, quartic)


def fixed(D, e):
    # At 2, find a pair of odd unit quotients via the square criterion mod 8.
    assert any((f-e) % 8 == (g-D//e) % 8 == 0
               for z in range(8) for f, g in [forms(1, z)])
    # At 3 and 5 use (-1,4), with F+ = 1 and F- = 129.
    f, g = forms(-1, 4)
    assert (f, g) == (1, 129)
    for r in (3, 5):
        div = 3 if r == 3 else 1
        units = {i*i % r for i in range(1, r)}
        assert f*e % r in units and (g//div)*(D//e//div) % r in units


def local_tests():
    primes = [n for n in range(7, 260) if prime(n)]
    ps = [n for n in primes if n % 12 == 7 and n % 5 in (2, 3)]
    qs = [n for n in primes if n % 12 == 1 and n % 5 in (1, 4)]
    cases = [(p, list(s)) for p in ps for k in range(4) for s in combinations(qs, k)
             if family([p, *s])]
    assert len(cases) == 90
    cases += [(7, [61, 769]), (7, [61, 1801, 4441])]
    counts = Counter()
    attempts = accepted = comparisons = 0
    for p, s in cases:
        D = 3*p*prod(s)
        answers = systems(p, s)
        counts[sum(answers.values())] += 1
        for e, outcome in answers.items():
            fixed(D, e)
            checks = [ramified(D, e, r) for r in [p, *s]]
            assert all(checks) == outcome, (D, e, outcome, checks)
            attempts += 1
            accepted += int(outcome)
            for r in primes[:12]:
                if D % r:
                    good_counts(D, e, r)
                    comparisons += 1
    assert counts == {0: 28, 1: 55, 2: 9}
    assert systems(7, [109]) == {1: False, 109: False}
    assert systems(67, [241]) == {1: True, 241: True}
    assert not any(systems(43, [181, 229]).values())
    assert not any(systems(7, [61, 1801, 4441]).values())
    return attempts, accepted, comparisons


def point():
    D = 3*7*109
    E = (-41*D, 400*D**2, 0)
    x, y = Fraction(328125, 4), Fraction(76899375, 8)
    assert cubic(E, x) == y*y and y
    assert [order(E, q) for q in (11, 17)] == [8, 20]
    assert graph(7, [109]) == ([], [1, 109], [1])
    assert graph(7, [61, 1801, 4441]) == (
        [(7, 61), (7, 4441), (61, 1801), (1801, 4441)], [1, 270901], [1])


def records():
    for t in range(4, 10001):
        f, g = forms(1, t)
        assert f > g > 0 and gcd(f, g) == 1
        # Separate the factors before dividing out squares.
        r, s = [prod(q for q, i in factors(n).items() if i % 2) for n in (f, g)]
        D = r*s
        if D % 3:
            continue
        # Only factor the smaller input pieces, never their large product.
        spec = family(sorted((set(factors(r)) | set(factors(s))) - {3}))
        if spec is None:
            continue
        p, qs = spec
        x, e = (1, r) if r % 3 else (-1, s)
        assert (D//3//p) % e == 0
        h, k = forms(x, t)
        u, v = isqrt(h//e), isqrt(k//(D//e))
        assert (e*u*u, (D//e)*v*v) == (h, k)
        w = u*v
        assert D*w*w == f*g
        choices = systems(p, qs)
        assert choices[e]
        lifted = sorted(a for a in choices if choices[a])
        X, Y = Fraction(D, t*t), Fraction(D*D*w, t**3)
        assert cubic((-248*D, 16*D*D, 0), X) == Y*Y and Y
        yield (t, D, w, x, e, u, v, len(lifted), ' '.join(map(str, lifted)))


def main():
    point()
    a, b, c = local_tests()
    rows = list(records())
    assert len(rows) == len(set(row[1] for row in rows)) == 491
    counts = Counter(r[7] for r in rows)
    assert counts == {1: 308, 2: 166, 4: 17}
    with (ROOT/'quartics.csv').open(newline='', encoding='utf8') as handle:
        old = [(int(r['t']), int(r['D']), int(r['w'])) for r in csv.DictReader(handle)]
    assert old == [r[:3] for r in rows if r[7] == 1]
    if sys.argv[1:] == ['--csv']:
        writer = csv.writer(sys.stdout, lineterminator='\n')
        writer.writerow(['t', 'D', 'w', 'X', 'e', 'U', 'V', 'count', 'locally_soluble_e'])
        writer.writerows(rows)
    else:
        assert not sys.argv[1:]
        print('PASS: point and reductions at D=2289, graph controls')
        print('92 twists,', a, 'systems,', b, 'everywhere locally soluble,', c, 'good-prime count comparisons')
        print('Quartic records by number of locally soluble systems', sorted(counts.items()))
        print('PASS: 491 distinct twists with rational lifts, including all 308 quartic records')


if __name__ == '__main__':
    main()
