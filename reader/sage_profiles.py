"""Optional Sage/PARI replay for Sections 24-25. Check all eight vertices.
The proof uses exact local formulas. No regulator or Sha estimate is input here.
"""
import csv
import json
import sys
from pathlib import Path
from itertools import combinations
from sage.all import ZZ, pari, EllipticCurve, QQ
from sage.schemes.elliptic_curves.descent_two_isogeny import two_descent_by_two_isogeny_work as descent

if not __debug__:
    raise SystemExit('Enable assertions')
root = Path(__file__).resolve().parent
sys.path.insert(0, str(root))
from tree import models
pari.default('nbthreads', 1)
pari.setrand(814)


def inputs():
    rows = set()
    for name in ['lifts', 'rank3']:
        with (root/(name+'.csv')).open() as handle:
            rows.update(int(row['D']) for row in csv.DictReader(handle))
    rows.update(x[0] for x in json.loads((root/'points.json').read_text()))
    return sorted(rows | {2289, 14889, 48441, 5346921, 10245746721})


def local(D):
    V = ['M', 'L', 'R', 'H', 'Ls', 'Lm', 'Rm', 'Rl']
    C = models(4, 3, 5, int(D))
    assert C[3] == [-14*D, 625*D**2]
    primes = (10*D).prime_divisors()
    assert primes[:3] == [2, 3, 5] and D.is_squarefree() and D % 8 == 1
    assert sum(q % 4 == 3 for q in primes[3:]) == 1
    signatures, torsion = [], []
    weights = [4, 4, 2, 2, 4, 2, 1, 1]
    for j, (A, B) in enumerate(C):
        E = pari.ellinit([0, A, 0, B, 0])
        gl = pari.ellglobalred(E)
        assert ZZ(gl[0]).prime_divisors() == primes
        # Normalized real ratio on the displayed model times its minimal scale.
        period = weights[j]*int(gl[1][0])
        cs = [int(pari.elllocalred(E, q)[3]) for q in primes]
        n = int(pari.elltors(E)[0])
        torsion.append(n)
        signatures.append((period, cs, n))
    assert [s[0] for s in signatures] == [4, 4, 4, 2, 4, 2, 4, 2]
    assert [s[1][2] for s in signatures] == [4, 2, 2, 8, 1, 1, 1, 1]
    assert [int(ZZ(t).valuation(2)) for t in torsion] == [2, 2, 2, 1, 1, 1, 1, 1]
    assert [signatures[3][1][i] for i in range(3)] == [2, 2, 8]
    for q, c in zip(primes[3:], signatures[3][1][3:]):
        assert c == (2 if q % 4 == 3 else 4)
    pairs = [(V[i], V[j]) for i, j in combinations(range(8), 2)
             if signatures[i] == signatures[j]]
    assert pairs == [('L', 'R'), ('Ls', 'Rm'), ('Lm', 'Rl')], (D, pairs)


def one(D, x):
    # Test all subsets by actual preimages under the two dual isogenies.
    R = EllipticCurve([0, -68*D, 0, 256*D**2, 0])
    P = [R(0, 0), R(4*D, 0), R.lift_x(QQ(x))]
    sizes = []
    for t in (4, 64):
        h = R.isogeny(R(t*D, 0)).dual()
        f = h.x_rational_map()
        masks = []
        for mask in range(8):
            T = sum((p for i, p in enumerate(P) if mask >> i & 1), R(0))
            if T.is_zero() or any(h(U) == T for u in
                                  (f.numerator()-T[0]*f.denominator()).roots(multiplicities=False)
                                  for U in h.domain().lift_x(u, all=True)):
                masks.append(mask)
        sizes.append(8//len(masks))
    assert sizes == ([8, 8] if D == 2289 else [4, 8])
    orders = []
    for a, b in [(-41,400), (34,225), (-161,6480), (79,-80), (-56,-240), (124,3840)]:
        _, n, _, m = descent(ZZ(-2*a*D), ZZ((a*a-4*b)*D**2), selmer_only=1, proof=1)
        orders.append([int(n), int(m)])
    assert orders == [[2,4], [4,8], [1,8], [1,8], [2,16], [2,16]]
    return [D, sizes, orders]


if __name__ == '__main__':
    for D, x in [(2289, '3924'), (14889, '8578900/9')]:
        print(json.dumps(one(D, x)), flush=True)
    ds = inputs()
    for d in ds:
        local(ZZ(d))
    print(json.dumps(dict(twists=len(ds), models=8*len(ds), pairs_per_class=3)))
