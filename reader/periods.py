"""Additional tests for the four period-only families, using exact minimal models."""
from pathlib import Path
from collections import Counter
from math import isqrt
import sys, json

sys.path.insert(0, str(Path(__file__).resolve().parent))
from tree import two, models, pari
from verify import COEFS


def minimal_scales(C, count, exact):
    A = [pari.ellinit([0,a,0,b,0]) for a,b in C]
    assert len(set(str(e.j()) for e in A)) == count
    if exact:
        members = pari.ellisomat(A[0],0,1)[0]
        def label(e):
            return tuple(map(int,pari.ellminimalmodel(e)[:5]))
        assert {label(e) for e in A} == {label(pari.ellinit(m)) for m in members}
    return [int(pari.ellglobalred(e)[1][0]) for e in A]


def blocks(C, weights, expected, exact):
    u = minimal_scales(C, len(C), exact)
    values = [x*y for x,y in zip(u,weights)]
    assert sorted(Counter(values).values()) == expected
    return values


def main():
    assert __debug__
    count = 0
    checks = 0
    even_count = 0
    for d in range(1,121):
        if any(d%(k*k)==0 for k in range(2,isqrt(d)+1)):
            continue
        exact = d<=15
        count += 1
        for a,b,expected in [(3,4,[1,2,2,3]),(4,3,[3,5])]:
            blocks(models(a,b,5,d),[4,4,2,2,4,2,1,1],expected,exact)
        L = [50*d,49*d*d]
        R = two(*L,0)
        assert R == [-100*d,36*64*d*d]
        C = [L,R,two(*L,-49*d),two(*L,-d),two(*R,36*d),two(*R,64*d)]
        # Real ratios on the displayed equations, relative to L and scaled by 4.
        out = blocks(C,[4,2,4,2,1,1],[2,4],exact)
        assert [2*x for x in out] == [out[0]*k for k in [2,2,2,1,2,1]]
        checks += 3*int(exact)
        if d%2 == 0:
            C = [[a*d,b*d*d] for a,b in COEFS]
            out = blocks(C,[1]*6,[6],exact)
            assert out == [1]*6
            even_count += 1
            checks += int(exact)
    print(json.dumps(dict(T8_34=count,T8_43=count,T6=count,R6=even_count,
                          full_classes=checks)))


if __name__ == '__main__':
    if not __debug__: raise SystemExit('Use assertions')
    main()
