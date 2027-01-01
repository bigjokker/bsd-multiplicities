"""Adapted from Fable522's rank3_reduce.py and reduce_rank1.py.
The helper test_images also accepts three points for the rank-one
examples of Section 24. Running this file checks the six rank-three rows.
For each of 31 nonempty subsets, use a good reduction to rule out
divisibility by two. For each of the three isogenies into R, find either a
finite-field obstruction or an actual rational preimage. The sign chosen
for the quotient's y-coordinate does not change the image subgroup.
The three cokernel orders use the rank-three upper bound of Section 22.
Print JSON lines with witness primes and rational preimages. Subset bits
here run from P1 at the left to P5 at the right, in the order of Section 23.
"""
from pathlib import Path
import csv, json, itertools
from fractions import Fraction as Fr
from math import isqrt

PRIMES = [l for l in range(7, 1200) if all(l % q for q in range(2, isqrt(l) + 1))]


def sqrt_rat(q):
    q = Fr(q)
    if q < 0: return None
    n, d = isqrt(q.numerator), isqrt(q.denominator)
    return Fr(n, d) if n * n == q.numerator and d * d == q.denominator else None


def add(P, Q, a, b, inv=lambda z: 1 / z):
    """y^2 = x^3 + a x^2 + b x over Q (Fractions) or F_l (pass inv)"""
    if P is None: return Q
    if Q is None: return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2 and (y1 + y2) == 0: return None
    if x1 == x2:
        lam = (3 * x1 * x1 + 2 * a * x1 + b) * inv(2 * y1)
    else:
        lam = (y2 - y1) * inv(x2 - x1)
    x3 = lam * lam - a - x1 - x2
    return (x3, -(y1 + lam * (x3 - x1)))


def addl(P, Q, a, b, l):
    if P is None: return Q
    if Q is None: return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2 and (y1 + y2) % l == 0: return None
    if x1 == x2:
        lam = (3 * x1 * x1 + 2 * a * x1 + b) * pow(2 * y1, -1, l) % l
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, l) % l
    x3 = (lam * lam - a - x1 - x2) % l
    return (x3, (-(y1 + lam * (x3 - x1))) % l)


def points_mod(a, b, l):
    sq = {}
    for t in range(l):
        sq.setdefault(t * t % l, []).append(t)
    pts = [None]
    for x in range(l):
        for y in sq.get((x * x * x + a * x * x + b * x) % l, []):
            pts.append((x, y))
    return pts


def phi(P, a, b):
    """phi_{a,b} on points; kernel (0,0); works over Q (Fractions) -- returns point on E_{-2a, a^2-4b}"""
    if P is None: return None
    x, y = P
    if x == 0: return None
    return (y * y / (x * x), y * (b - x * x) / (x * x))


def phil(P, a, b, l):
    if P is None: return None
    x, y = P
    if x % l == 0: return None
    ix = pow(x, -2, l)
    return (y * y * ix % l, y * (b - x * x) * ix % l)


def preimage(P, a, b):
    """rational Q on E_{a,b} with phi_{a,b}(Q) = P (P on E_{-2a,a^2-4b}), or None"""
    if P is None: return None
    X, Y = P
    if X == 0 and Y == 0:
        # (0,0) on the target is the image of the other 2-torsion points of E_{a,b} (roots of x^2+ax+b)
        r = sqrt_rat(a * a - 4 * b)
        if r is None: return None
        for x in ((-a + r) / 2, (-a - r) / 2):
            if x != 0 and x*x+a*x+b == 0 and phi((x, Fr(0)), a, b) == P:
                return (x, Fr(0))
        return None
    s = sqrt_rat(X)
    if s is None or X == 0: return None
    disc = (X - a) ** 2 - 4 * b
    r = sqrt_rat(disc)
    if r is None: return None
    for x in ((X - a + r) / 2, (X - a - r) / 2):
        if x == 0: continue
        for y in (s * x, -s * x):
            if y * y == x * (x * x + a * x + b) and phi((x, y), a, b) == P:
                return (x, y)
    return None


def run(row, label):
    D = int(row['D'])
    # The points are written on y^2=x(x-4D)(x-64D).
    G = [(Fr(0), Fr(0)), (Fr(4 * D), Fr(0))]
    # Each rational x below has denominator dividing w^2.
    for i in (1, 2, 3):
        u, w = int(row['a%d' % i]), int(row['b%d' % i])
        x = Fr(u, w * w); v = x * (x - 4 * D) * (x - 64 * D)
        y = sqrt_rat(v); assert y is not None and y != 0, 'not on R'
        G.append((x, y))
    return test_images(D, G, label)


def test_images(D, G, label):
    """Test the 2-torsion points and the supplied free generators modulo 2."""
    width = len(G)
    assert width in (3, 5)
    A, B = -68 * D, 256 * D * D
    assert all(y*y == x*(x*x+A*x+B) for x, y in G)
    bad = 30 * D
    for x, y in G:
        bad *= x.denominator*y.denominator
    goodl = [l for l in PRIMES if bad % l]
    # isogenies into R: (name, source model (a,b) in translated form, shift e, scale) ; P on R -> P' on target of phi
    # h: M -> R: M translated by 25D is E_{34D,225D^2}; phi lands exactly on R's own model (x unshifted).
    # dual of R -> R_e: R_e = E_{-2a,a^2-4b} with (a,b) = R translated by e; phi_{R_e} lands on E_{4a,16b} ~ (4x', 8y').
    isos = [('M->R (h)', (34 * D, 225 * D * D), 0, 1)]
    for e in (4 * D, 64 * D):
        a_t, b_t = 3 * e + A, 3 * e * e + 2 * A * e + B        # R translated by e
        isos.append(('dual R->R_%s' % ('m' if e == 4 * D else 'l'), (-2 * a_t, a_t * a_t - 4 * b_t), e, 4))
    res = {'D': D, 'row': label, 'two_indep': {}, 'membership': {}}
    # precompute per prime: 2R(F_l), images
    cache = {}

    def data(l):
        if l not in cache:
            Rp = points_mod(A % l, B % l, l)
            dbl = {addl(P, P, A % l, B % l, l) for P in Rp}
            ims = []
            for name, (a, b), e, sc in isos:
                img = set()
                for P in points_mod(a % l, b % l, l):
                    Q = phil(P, a % l, b % l, l)
                    if Q is None: img.add(None); continue
                    if sc == 1:
                        img.add(Q)
                    else:
                        x = Q[0] * pow(4, -1, l) % l; y = Q[1] * pow(8, -1, l) % l
                        img.add(((x + e) % l, y))
                ims.append(img)
            gl = [(G[j][0].numerator * pow(G[j][0].denominator, -1, l) % l,
                   G[j][1].numerator * pow(G[j][1].denominator, -1, l) % l) for j in range(width)]
            cache[l] = (dbl, ims, gl, len(Rp))
        return cache[l]
    vs = [v for v in itertools.product((0, 1), repeat=width) if any(v)]
    for v in vs:
        key = ''.join(map(str, v))
        wit = None
        for l in goodl[:120]:
            dbl, ims, gl, n = data(l)
            Q = None
            for j in range(width):
                if v[j]: Q = addl(Q, gl[j], A % l, B % l, l)
            if Q not in dbl:
                wit = l; break
        res['two_indep'][key] = wit
    for k, (name, (a, b), e, sc) in enumerate(isos):
        mem = {}
        for v in vs:
            key = ''.join(map(str, v))
            wit = None
            for l in goodl[:120]:
                dbl, ims, gl, n = data(l)
                Q = None
                for j in range(width):
                    if v[j]: Q = addl(Q, gl[j], A % l, B % l, l)
                if Q not in ims[k]:
                    wit = l; break
            if wit is not None:
                mem[key] = ['not in image', wit]; continue
            # exact rational Q_v and an explicit preimage
            Qv = None
            for j in range(width):
                if v[j]: Qv = add(Qv, G[j], Fr(A), Fr(B))
            if Qv is None:
                mem[key] = ['Q_v = O', None]; continue
            if sc == 1:
                Pt = Qv
            else:
                Pt = (4 * (Qv[0] - e), 8 * Qv[1])       # on E_{4a,16b}
            pre = preimage(Pt, Fr(a), Fr(b))
            if pre is not None:
                img = phi(pre, Fr(a), Fr(b))
                assert img == Pt
                mem[key] = ['preimage', [str(pre[0]), str(pre[1])]]
            else:
                mem[key] = ['inconclusive', None]
        inside = sum(1 for x in mem.values() if x[0] in ('preimage', 'Q_v = O'))
        incon = [kk for kk, x in mem.items() if x[0] == 'inconclusive']
        res['membership'][name] = {'detail': mem, 'in_image_nonzero': inside, 'inconclusive': incon,
                                   f'cokernel_order_if_rank{width-2}': (2**width // (inside + 1)) if not incon else None}
    res['two_independent_all'] = all(w is not None for w in res['two_indep'].values())
    res['max_witness_prime'] = max([w for w in res['two_indep'].values() if w] +
                                   [x[1] for m in res['membership'].values() for x in m['detail'].values() if x[0] == 'not in image'])
    return res


def main():
    if not __debug__:
        raise SystemExit('Enable assertions')
    root = Path(__file__).resolve().parent
    with (root/'rank3.csv').open(newline='') as handle:
        data = list(csv.DictReader(handle))
    positive = excluded = 0
    for label, row in zip(['I', 'II', 'III', 'IV', 'V', 'VI'], data, strict=True):
        result = run(row, label)
        assert result['two_independent_all'] and len(result['two_indep']) == 31
        assert result['max_witness_prime'] <= 61
        for m in result['membership'].values():
            assert not m['inconclusive'] and len(m['detail']) == 31
            for verdict, value in m['detail'].values():
                if verdict == 'preimage':
                    positive += 1
                else:
                    assert verdict == 'not in image' and value in PRIMES
                    excluded += 1
        print(json.dumps(result, separators=(',', ':')))
    assert (positive, excluded) == (30, 528)


if __name__ == '__main__':
    main()
