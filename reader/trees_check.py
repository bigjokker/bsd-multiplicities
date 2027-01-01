"""Stress tests only. The proofs use no sampling. Run under Sage Python."""
import sys,json
from pathlib import Path
from itertools import product
from math import gcd
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parent))
from tree import signature,v,models,pari
from sage.all import EllipticCurve, QQ, ZZ
if not __debug__: raise SystemExit("Use assertions")


def tree_check():
    stats=Counter()
    for m in range(2,38):
        for n in range(1,m):
            if (m+n)%2==0 or gcd(m,n)!=1:continue
            c=m*m+n*n
            for a,b in [(m*m-n*n,2*m*n),(2*m*n,m*m-n*n)]:
                for D in [1,3,5,7,2,6,10,14]:
                    S=[k for k,_,_ in signature(a,b,c,D)]
                    relative=[k-S[0] for k in S]
                    if a%2==0:
                        expected=[0,0,0,-1,0,-1]+([0,-1] if v(c-b)==1 else [-1,0])
                    else:
                        expected=[0,1,-1,-1]+([2,0] if v(c+a)==1 else [1,1])+[-2,-2]
                    assert relative==expected
                    colors=[0,1,1,1,0,0,0,0]
                    assert max(Counter((i<3,r) for i,r in enumerate(relative)).values())<=3
                    assert max(Counter((i<3,r,colors[i]) for i,r in enumerate(relative)).values())<=2
                    stats[tuple(relative)]+=1
    print(json.dumps(dict(T8=sum(stats.values()),predictions=list(stats.items()))))


def small():
    # Logs to base 2. s,m,l in increasing order of roots. At most one u=2.
    stars=[]
    for ds in product([0,1],repeat=3):
        if sum(ds)>1:continue
        s,m,l=ds
        leaves=[s,m-1,l-1]
        assert len(set(leaves))>=2
        stars.append(leaves)
    count=0
    for L,R in product(stars,repeat=2):
        if L[2]!=-R[0]:continue
        all_periods=[0,L[2],L[0],L[1],L[2]+R[1],L[2]+R[2]]
        assert max(Counter(all_periods).values())<=4
        assert len(set(all_periods[2:]))>=2
        count+=1
    print(json.dumps(dict(T4=len(stars),T6=count)))


def extra():
    for a,b in [(4,3),(3,4),(8,15),(20,21)]:
        c=int(ZZ(a*a+b*b).sqrt())
        for t in (1,3,10):
            C=[pari.ellinit([0,A,0,B,0]) for A,B in models(a,b,c,t)]
            assert len(set(str(c.j()) for c in C))==8
            assert len(pari.ellisomat(C[0],0,1)[0])==8
    for t in (1,-1,2,-2,5,-5,7,-7,11,-11):
        E=EllipticCurve([0,16*t**3])
        F=EllipticCurve([0,-432*t**3])
        G=EllipticCurve([-480*t*t,4048*t**3])
        assert [a.discriminant().valuation(3) for a in (E,F,G)]==[3,9,5]
        assert len(pari.ellisomat(pari.ellinit(list(E.ainvs())),0,1)[0])==4
        for A in (F,G):
            e=E.minimal_model()
            B=A.minimal_model()
            h=next(g for g in e.isogenies_prime_degree(ZZ(3)) if g.codomain().is_isomorphic(B))
            assert abs(h.scaling_factor()*h.codomain().isomorphism_to(B).u)==1
    print(json.dumps(dict(T8_classes_checked=12,L4_checked=10)))


if __name__=="__main__":
    small()
    tree_check()
    extra()
