"""Sections 24 and 25. Integer and rational arithmetic only."""
import csv
import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit('Enable assertions')
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from degree16 import SCALE, image, model, two_torsion
from lifts import forms, systems
from finite_fibres import test_images
from rank3 import representative, kernel
from residues import family, graph, selmer
from verify import add, cubic, density, derivative, invariants

TEX = ''.join((ROOT/'multiplicities.tex').read_text(encoding='utf8').split())


def middle():
    D = 129
    M = model('M', D)
    A, B = M[0]+3*16*D, derivative(M, 16*D)
    H = (-2*A, A*A-4*B, 0)
    assert (A, B) == (7*D, -144*D*D) and H == (-14*D, 625*D**2, 0)
    assert two_torsion(H) == 2
    c4, delta = invariants(H)
    assert c4 % 5 and H[0] % 5 in (1, 4)  # split tangent cone y^2 = -14D x^2
    assert delta % 5**8 == 0 and delta % 5**9
    trace = []
    assert density(5, (-1, -H[0], -H[1], 0, 1, 0), trace=trace) == (31, 3)
    assert trace == [[3, 1], [8, 1], [8, 1], [8, 1], [4, 0]]
    assert '3,8,8,8,4' in TEX
    # Period weights come from (3), independently tested in trees_check.py.
    periods = dict(M=2, H=1, L=2, R=2, Ls=2, Rm=2, Lm=1, Rl=1)
    sig = {}
    for label, period in periods.items():
        a, b, _ = H if label == 'H' else model(label, D)
        u = 1 if label == 'H' else SCALE[label]
        total, smooth = density(5, (-1, -a//u**2, -b//u**4, 0, 1, 0))
        sig[label] = period, Q(1+total, 1+smooth)
    pairs = [(i, j) for i, j in combinations(sig, 2) if sig[i] == sig[j]]
    assert pairs == [('L', 'R'), ('Ls', 'Rm'), ('Lm', 'Rl')]
    assert [c for _, c in sig.values()] == [4, 8, 2, 2, 1, 1, 1, 1]
    print('PASS eight curves, c5', [int(c) for _, c in sig.values()], 'possible pairs', pairs)


def primary_examples():
    log = [json.loads(s) for s in (ROOT/'sage_profiles.jsonl').read_text().splitlines()]
    examples = [(2289, 109, Q(3924), Q(1710864), -327, 8, 2),
                (14889, 709, Q(8578900, 9), Q(442359280, 27), 1, 4, 4)]
    for j, (D, q, x, y, d, c, exponent) in enumerate(examples):
        assert D == 3*7*q and family([7,q]) == (7, [q])
        assert graph(7, [q]) == ([], [1,q], [1])
        # Here a=1, b=2 and r=1. By Section 22, m_u=b since S_M=0.
        # Equation (8) has no rational point, so the bound in Section 25
        # would fail without its hypothesis.
        assert systems(7, [q]) == {1: False, q: False}
        f, g = selmer(7, [q])
        assert y*y == cubic(model('R', D), x)
        # A rational argument differs from numerator*denominator by a square.
        classes = [representative(v.numerator*v.denominator, [7,q])
                   for v in [x, x-4*D, x-64*D]]
        assert classes == [q, d, -3 if D == 2289 else q]
        sizes = [8//len(kernel([-D, t, w])) for t, w in zip((-15, -15*D), classes[1:])]
        assert sizes == [c, 8]
        # A second route via finite reductions and actual rational preimages.
        points = [(Q(0), Q(0)), (Q(4*D), Q(0)), (x, y)]
        result = test_images(D, points, 'rank one')
        assert result['two_independent_all'] and len(result['two_indep']) == 7
        boxes = list(result['membership'].values())
        for box in boxes:
            assert not box['inconclusive'] and len(box['detail']) == 7
            assert all(t[0] in ('preimage', 'not in image') for t in box['detail'].values())
        assert [box['cokernel_order_if_rank1'] for box in boxes] == [4, c, 8]
        print('PASS rank-one reductions at', D, 'all 21 image tests decided')
        assert log[j] == [D, sizes, [[len(h), n] for h, n in zip(f, g)]]
        k = c//4
        assert 4//k == exponent
        line = rf'{D}&{q}&$({x},{y})$&' + '$' + rf'{d}$&{c}&$(\Z/{exponent})^2$'
        assert line in TEX, line
        print('D', D, 'Kummer classes', classes, 'orders', sizes,
              'predicted primary group on Rm', (exponent, exponent))


def double_quotient(D, X, Z, W):
    R, Y = model('R', D), model('Rl', D)
    t = Q(X, Z)
    x = D*t*t
    y = Q(D*D*X*W, Z**3)
    assert y*y == cubic(Y, x)
    # Dual of the isogeny at 64D on R, including scaling and translation.
    z = (x+4*D)**2/(4*x)
    w = y*(1-16*D**2/x**2)/8
    assert w*w == cubic(R, z) and z/D == ((t*t+4)/(2*t))**2
    assert image(R, Y, (z, w), 64*D) == add(Y, (x,y), (x,y))
    # The abscissas z of the two lifts are a +/- b*sqrt(D).
    # Their product after translation by -64D is the kernel coefficient.
    # For u = z-64D and v = +/- t*sqrt(D)*u, the image ordinate is
    # +/- t*sqrt(D)*(u - 3840*D^2/u). Both choices give y.
    a, b = D*(t*t+4)/2, Q(D*W, 2*Z*Z)
    assert b and t and (a-64*D)**2-D*b*b == 3840*D*D
    for sign in (1, -1):
        coeff = sign*b
        assert sign*2*D*t*coeff == y
        assert (a*a+D*coeff**2, 2*a*coeff) == (
            (4*D+x)*a-64*D*x, (4*D+x)*coeff)
        # Compare the two rational coefficients for both square roots of x/D.
        for root in (t, -t):
            left = D*forms(root, 1)[0]
            c = a+8*D*root
            assert left and (a*left, coeff*left) == (c*c+D*b*b, 2*coeff*c)
    return x, y


def split():
    with (ROOT/'lifts.csv').open(newline='') as handle:
        data = list(csv.DictReader(handle))
    assert len(data) == 491
    for row in data:
        double_quotient(*[int(row[k]) for k in ('D','X','t','w')])
    D = 200001
    assert D == 3*163*409 and systems(163, [409]) == {1: True, 409: True}
    points = []
    for e, X, Z, U, V in [(1,-728,23,514,2), (409,-36061,170416,6841,21007)]:
        assert gcd(X, Z) == 1 and forms(X, Z) == (e*U*U, (D//e)*V*V)
        assert f'{e}&{X}&{Z}&{U}&{V}' in TEX
        x, y = double_quotient(D, X, Z, U*V)
        assert y < 0
        points.append((x, y))
    # Translate by h(T) for T=P4-P3+P1 from certificate VI. Adding P1
    # chooses the smaller representative related by t -> 4/t on the quartic.
    R, Y = model('R', D), model('Rl', D)
    def point(u, v):
        t = u*(u-4*D*v*v)*(u-64*D*v*v)
        assert t == isqrt(t)**2
        return Q(u, v*v), Q(isqrt(t), v**3)
    with (ROOT/'rank3.csv').open(newline='') as handle:
        row = next(r for r in csv.DictReader(handle) if int(r['D']) == D)
    P, S = [point(int(row['a'+j]), int(row['b'+j])) for j in ['1', '2']]
    T = add(R, add(R, (P[0], -P[1]), S), (Q(0), Q(0)))
    v = T[0]
    assert representative(v.numerator*v.denominator, [163,409]) in (409, 489)
    # Use the sign of the normalized quotient in Section 15. The two
    # displayed Q_e have negative ordinates, so start at -Q_1.
    start = (points[0][0], -points[0][1])
    hT = image(R, Y, T, 64*D)
    minus_hT = (hT[0], -hT[1])
    assert add(Y, start, hT) == points[1]
    assert add(Y, points[1], minus_hT) == start
    wrong = add(Y, start, minus_hT)
    assert wrong is not None and wrong[0] != points[1][0]
    print('PASS both signs and both lifts on 491 records and the two D=200001 systems')
    print('PASS -Q_1 + h(T) = Q_409 and inverse translation. Wrong sign rejected.')
    print('PASS: rational translation changes the split index from 1 to 409')


if __name__ == '__main__':
    middle()
    primary_examples()
    split()
