"""Optional second calculation using Sage, PARI and eclib. Run in Sage Python."""
from sage.all import EllipticCurve, ZZ, QQ, GF, pari, AA, PolynomialRing
from sage.libs.eclib.all import mwrank_EllipticCurve
from sage.env import SAGE_VERSION
import json
from itertools import combinations
from pathlib import Path
import sys
if not __debug__:raise SystemExit("Use assertions")
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import COEFS, WITNESSES, ORDER
pari.default("nbthreads",1)
pari.setrand(17)


def h(E,F,p):
    f = next(g for g in E.isogenies_prime_degree(ZZ(p)) if g.codomain().is_isomorphic(F))
    j = f.codomain().isomorphism_to(F)
    return f,j


def arrow(E,F,p):
    g,i=h(E,F,p)
    u=abs(g.scaling_factor()*i.u)
    x=g.kernel_polynomial().roots(QQ,multiplicities=False)[0]
    poly=E.defining_polynomial()
    y2=-poly(x,0,1)
    if p==2:
        assert E.discriminant()<0<F.discriminant() and y2==0
        return int(u)
    return str(QQ(u)/(3 if y2>0 else 1))


def sel2(E):
    eq=mwrank_EllipticCurve(list(E.ainvs()))
    eq.two_descent(verbose=False,selmer_only=True)
    return int(eq.selmer_rank())


def exact_group(C):
    A,M=pari.ellisomat(pari.ellinit(list(C[0].ainvs())),0,1)
    S={tuple(map(int,pari.ellminimalmodel(pari.ellinit(e))[:5])) for e in A}
    T={tuple(map(int,e.minimal_model().ainvs())) for e in C}
    assert S==T and len(S)==len(C)
    return len(S)


def check(t):
    C=[EllipticCurve([0,a*t,0,b*t*t,0]) for a,b in COEFS]
    expected=ZZ(7*t).squarefree_part()
    ref=EllipticCurve([1,1,0,-25,-111])
    assert ref.quadratic_twist(expected).is_isomorphic(C[0])
    assert all(e.is_global_minimal_model() and e.torsion_order()==2 for e in C)
    assert [list(map(int,e.tamagawa_numbers())) for e in C]==ORDER[t]
    assert len({e.j_invariant() for e in C})==6
    assert len({e.conductor() for e in C})==1
    v=[arrow(C[i],C[i+1],2) for i in (0,2,4)]
    w=[arrow(C[i],C[i+2],3) for i in (0,1,2,3)]
    assert v==[1]*3 and w==[("1" if t>0 else "1/3")]*4
    dims=[sel2(e) for e in C]
    assert dims==[3]*6
    j,u,z,_=WITNESSES[t]
    B=C[j-1]
    P,Q=B(*u),B(*z)
    for V in (P,Q,P+Q):
        assert all(not (V+T).division_points(2) for T in B.torsion_points())
    report=dict(t=t,twist_of_98a=int(expected),size=exact_group(C),conductor=int(B.conductor()),
                sel2=dims,vertical=v,horizontal=w)
    if t>0:
        X=PolynomialRing(QQ,"x").gen()
        bnf=pari.bnfinit(pari(X**2-3*t),1)
        assert pari.bnfcertify(bnf)==1
        report["classgroup"]=list(map(int,bnf.bnf_get_cyc()))
        assert sum(i%3==0 for i in report["classgroup"])==int(t==32522)
    if t==32522:
        ref7406=EllipticCurve([1,0,1,-276,-3586])
        assert ref.quadratic_twist(161).is_isomorphic(ref7406)
        assert ref7406.quadratic_twist(1414).is_isomorphic(C[0])
        for i in (0,4):
            f,k=h(B,C[i],3)
            I,J=k(f(P)),k(f(Q))
            for R in [I,J,I+J,I-J]:
                assert not R.division_points(3)
        report["rational_index_one_both"]=True
    print(json.dumps(report),flush=True)


def check_odd():
    C=[EllipticCurve([0,-1,0,a,b]) for a,b in [(8,-16),(-72,496),(-7352,245104)]]
    assert exact_group(C)==3 and all(e.torsion_order()==1 and e.conductor()==208 for e in C)
    assert [list(e.tamagawa_numbers()) for e in C]==[[4,1],[4,3],[4,1]]
    assert all(arrow(X,Y,3)=="1" for X,Y in zip(C,C[1:]))
    assert all(sel2(e)==1 for e in C)
    P=C[0](4,8)
    assert not P.division_points(3)
    for X,Y in zip(C,C[1:]):
        f,j=h(X,Y,3)
        P=j(f(P))
    roots=P.division_points(3)
    assert roots and not roots[0].division_points(3)
    print(json.dumps(dict(odd=208,rank=1,index=3)))


if __name__=="__main__":
    print(json.dumps(dict(sage=SAGE_VERSION,pari=str(pari.version()))))
    for t in WITNESSES:check(t)
    check_odd()
