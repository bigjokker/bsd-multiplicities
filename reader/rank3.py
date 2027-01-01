"""Sections 22-23. Exact Kummer and rank-three certificates, no Sage needed."""
import csv
import sys
from itertools import product
from math import prod, gcd, isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit('Enable assertions')
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from residues import family, graph, selmer
from verify import factors


def square(n):
    return n >= 0 and isqrt(n)**2 == n


def representative(n, primes):
    """Remove square factors. Prove what is left by one integer square root."""
    assert n
    sign = 1 if n > 0 else -1
    original = n
    n = abs(n)
    d = sign
    for p in [2, 3, 5, *primes]:
        while n % (p*p) == 0:
            n //= p*p
        if n % p == 0:
            d *= p
            n //= p
    assert square(n) and d*n != 0 and square(original//d)
    return d


def kernel(values):
    # Masks for dependencies in squareclasses. First input is bit zero.
    return [mask for mask in range(1 << len(values))
            if square(prod(v for j, v in enumerate(values) if (mask >> j) & 1))]


def check(D, points):
    assert D % 3 == 0 and D % 9
    primes = sorted(factors(D//3))
    assert 3*prod(primes) == D
    p, qs = family(primes)
    edges, H, H0 = graph(p, qs)
    assert len(H0) == 2 and not edges
    a, b = len(H0), len(H)
    forward, dual = selmer(p, qs)
    assert [len(t) for t in forward] == [2*a, 2*b, a, a, b, 2*a]
    assert dual == [4*a, 4*b, 8*a, 8*a, 8*b, 16*a]
    # First two rows come from x = 0 and x = 4D. At a zero of x-4D,
    # use the product of the other two root differences.
    rows = [(-4*D, -64*D), (4*D*(-60*D), -60*D)]
    for u, v in points:
        assert u > 0 and v > 0 and gcd(u, v) == 1
        s, t = u-4*D*v*v, u-64*D*v*v
        assert u*s*t and square(u*s*t)
        rows.append((s, t))
    rows = [tuple(representative(w, primes) for w in pair) for pair in rows]
    assert len(rows) == 5
    k, l = [kernel(col) for col in zip(*rows)]
    assert set(k) & set(l) == {0}
    # The product image has at least 32 elements. Rational 2-torsion has
    # dimension two, and Section 22 bounds rank by 1 + 2 log_2(a).
    bound = 1 + 2*(a.bit_length()-1)
    assert bound == 3 and 2**(bound+2) == 32
    sizes = (32//len(k), 32//len(l))
    # Check both the regulator formula and the equality criterion in Section 22.
    for order, n in zip(sizes, (b, 2*a)):
        mdual = order//4
        m = 2**bound//mdual
        assert 4*mdual == order and mdual*m == 2**bound and n % m == 0
        assert (b*m == a*a) == (order == 8*b)
        if order == 8*b:
            assert m*n == a*a  # dual kernel on Sha has order one
    return p, qs, rows, k[1:], l[1:], sizes, tuple(order == 8*b for order in sizes)


if __name__ == '__main__':
    expected = {67682001: (16, 16), 79955121: (32, 16), 52152249: (16, 32),
                185972961: (32, 32), 70861809: (32, 32), 200001: (16, 8)}
    common = set()
    with (ROOT/'rank3.csv').open(newline='', encoding='ascii') as handle:
        data = [list(map(int, row)) for row in list(csv.reader(handle))[1:]]
    assert [row[0] for row in data] == list(expected)
    for i, (D, *record) in enumerate(data):
        points = list(zip(record[::2], record[1::2], strict=True))
        p, qs, rows, k, l, sizes, matches = check(D, points)
        assert expected[D] == sizes
        print('D', D, 'p', p, 'q', qs, 'classes', rows)
        print('  nonzero dependency masks', k, l, 'orders', sizes, 'matches', matches)
        if i < 4:
            assert [p % 8, *(q % 8 for q in qs)] == [3, 5, 5]
            common.add(matches)
    assert common == set(product((True, False), repeat=2))
    # Mutations must be rejected.
    for record in ([(1, 2), *points[1:]], [points[0], points[0], points[2]]):
        try:
            check(D, record)
        except AssertionError:
            continue
        raise AssertionError('Accepted corrupted certificate')
    print('PASS: six rank-three certificates, all four outcomes on one labelled graph, two mutations rejected')
