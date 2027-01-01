"""Independent SageMath 10.9 checks on six rank-three examples.
Use rational square tests on sums of points instead of a linear algebra routine.
Check both isogeny Selmer orders from the dual equation on each edge.
"""
import csv
import json
from itertools import combinations
from pathlib import Path
from sage.all import EllipticCurve, ZZ, pari
from sage.schemes.elliptic_curves.descent_two_isogeny import two_descent_by_two_isogeny_work as descent

if not __debug__:
    raise SystemExit('Enable assertions')
pari.default('nbthreads', 1)
pari.setrand(70004)
ROOT = Path(__file__).resolve().parent


def run(D, data):
    assert D.is_squarefree() and D % 24 == 9
    primes = (D//3).prime_divisors()
    assert all(s.kronecker(t) == 1 for s, t in combinations(primes, 2))
    assert sum(p % 4 == 3 for p in primes) == 1
    R = EllipticCurve([0, -68*D, 0, 256*D**2, 0])
    B = [R(0, 0), R(4*D, 0)]
    for i in range(0, 6, 2):
        B.append(R.lift_x(data[i]/data[i+1]**2))
    assert R.torsion_order() == 4
    # Test all projective combinations by rational fibres of Sage's dual maps.
    def has_preimage(phi, P):
        if P.is_zero():
            return True
        f = phi.x_rational_map()
        for t in (f.numerator() - P[0]*f.denominator()).roots(multiplicities=False):
            for Q in phi.domain().lift_x(t, all=True):
                if phi(Q) == P:
                    return True
        return False

    maps = [R.isogeny(R(x, 0)).dual() for x in (4*D, 64*D)]
    kernels = [[], []]
    for j in range(32):
        P = sum((Q for i, Q in enumerate(B) if j & (1 << i)), R(0))
        for i, phi in enumerate(maps):
            if has_preimage(phi, P):
                kernels[i].append(j)
    assert set(kernels[0]) & set(kernels[1]) == {0}
    sizes = [32//len(K) for K in kernels]
    forward, reverse = [], []
    for u, v in [(-41, 400), (34, 225), (-161, 6480), (79, -80), (-56, -240), (124, 3840)]:
        _, n, _, m = descent(-2*u*D, (u*u-4*v)*D**2, selmer_only=1, proof=1)
        forward.append(int(n))
        reverse.append(int(m))
    b = 2**(len(primes)-1)
    assert forward == [4, 2*b, 2, 2, b, 4] and reverse == [8, 4*b, 16, 16, 8*b, 32]
    return [int(D), kernels, sizes, forward, reverse, [s == 8*b for s in sizes]]


if __name__ == '__main__':
    with (ROOT/'rank3.csv').open() as handle:
        for row in list(csv.reader(handle))[1:]:
            D, *data = map(ZZ, row)
            print(json.dumps(run(D, data)), flush=True)
