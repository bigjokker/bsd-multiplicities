"""Exact arithmetic for BSD multiplicities. Python >=3.10. No imports from the workspace.
Read multiplicities.pdf for the mathematical deductions. Point coordinates are affine.
Curve subscripts in this program start at 1. There are no external input files.
"""
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod
import json

if not __debug__:
    raise SystemExit("Run with assertions enabled")

# y^2=x^3+a x^2+b x+c. Rows in the table of the paper are (a/t,b/t^2).
COEFS = [(11,32),(-22,-7),(-13,128),(26,-343),(-181,8192),(362,-7)]
WITNESSES = {
    -22: (3, (11,847), (242,6776), [(3,0),(5,0),(23,4)]),
    170: (1, (64,8192), (115200,39417600), [(3,0),(11,5),(23,3)]),
    182: (1, (126,12936), (338,25012), [(3,0),(5,0),(11,5)]),
    32522: (3, (93058,98707168), (329728,185801728), [(3,0),(5,0),(11,4)])
}
ORDER = {
    -22: [[4,1,4],[4,2,2],[4,3,4],[4,6,2],[4,1,4],[4,2,2]],
    170: [[4,2,1,2],[4,2,2,4]]*3,
    182: [[4,4,2]]*6,
    32522: [[4,4,4,2]]*6
}
# Each triple (p,a,b) eliminates a split prime above p by N(a+b sqrt(m)).
NORMS = {
    510: [ (19,15,1),(11,15,2),(13,17,1) ],
    546: [ (5,14,1),(17,23,1) ],
    97566: [(37,21,1),(281,202,1),(19,229,1),(193,271,1),(79,315,1),
            (311,345,1),(67,621,2),(151,1456,5),(283,2185,7),(239,3749,12),
            (139,31,1),(83,46,1),(137,61,1),(269,69,1),(173,101,1),
            (89,72,1),(103,108,1),(61,98,1),(167,120,1),(211,154,1),
            (149,57,1),(13,92,1),(191,27,1),(229,142,1),(131,87,1),
            (127,168,1),(73,175,1),(199,102,1),(277,184,1),(107,93,1),
            (223,195,1),(31,28,1),(71,198,1),(97,203,1),(263,231,2),
            (197,250,1),(53,289,1)]
}


def factors(n):
    n = abs(n)
    assert n
    out = {}
    q = 2
    while q*q <= n:
        while n % q == 0:
            n //= q
            out[q] = out.get(q,0)+1
        q += 1
    if n > 1:
        out[n] = 1
    return out


def prime(q):
    return q>1 and factors(q)=={q:1}


def fields(m):
    assert m%4==2 and prod(factors(m))==m and m%3==0
    bound = isqrt(m)
    split = {p for p in range(3,bound+1) if prime(p) and pow(m,(p-1)//2,p)==1}
    # Minkowski gives generators above p <= floor(sqrt(m)). Ignore the
    # inert and ramified primes, trivial in Cl/3. Keep an explicit free set.
    known = {5} if m==97566 else set()
    assert known <= split
    for p,a,b in NORMS[m]:
        assert gcd(a,b)==1 and p in split-known
        N = factors(a*a-m*b*b)
        assert N.get(p,0)%3
        for q,e in N.items():
            if q!=p and e%3 and m%q:
                assert q in known
        known.add(p)
    assert split==known
    return len(split)-len(NORMS[m])


def cubic(E,x):
    a,b,c = E
    return ((x+a)*x+b)*x+c


def derivative(E,x):
    a,b,_ = E
    return (3*x+2*a)*x+b


def invariants(E):
    a,b,c = E
    return 16*(a*a-3*b),16*(a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c)


def density(q,co,depth=0,trace=None):
    """Return q times the integral affine measure and the root smooth count."""
    assert depth < 100
    if trace is not None:
        if depth==len(trace):trace.append([0,0])
    a,b,c,d,e,h = co
    smooth = children = 0
    for x in range(q):
        s = ((a*x+b)*x+c)*x+d
        u = (3*a*x+2*b)*x+c
        for y in range(q):
            w = s+(e*y+h)*y
            if w%q: continue
            v = 2*e*y+h
            if u%q or v%q:
                smooth += 1
            elif w%(q*q)==0:
                branch = (q*a,3*a*x+b,u//q,w//(q*q),e,v//q)
                if trace is not None:trace[depth][1]+=1
                children += density(q,branch,depth+1,trace)[0]
    if trace is not None:trace[depth][0]+=smooth
    return smooth+children,smooth


def local(E,bad):
    a,b,c = E
    c4,delta = invariants(E)
    vals = factors(delta)
    assert sorted(vals)==bad
    # Integral c4 has 2-adic valuation 0 or at least 4.
    for q,e in vals.items():
        if e<12 or c4%q**4 or (q==2 and c4%128==64):continue
        # Three rank-one models. An integral scaling by 2 would require
        # f'(r) even, f(r)=0 mod 16 and a+3r a square mod 4.
        assert q==2 and a==-1 and b%16==8 and c%16==0
        assert not any(derivative(E,r)%2==0 and cubic(E,r)%16==0 and
                       (a+3*r)%4 in (0,1) for r in range(16))
    ans = []
    for q in bad:
        total,n = density(q,(-1,-a,-b,-c,1,0))
        assert (total+1)%(n+1)==0
        ans.append((total+1)//(n+1))
    return ans


def order(E,q):
    assert prime(q) and invariants(E)[1]%q
    return 1+sum((y*y-cubic(E,x))%q==0 for x,y in product(range(q),repeat=2))


def torsion(E,target):
    # All good reduction orders are shared by the class. For each possible
    # residue characteristic omit that reduction when bounding its primary part.
    tests = [(q,order(E,q)) for q in range(3,100) if prime(q) and invariants(E)[1]%q]
    for k in range(2,len(tests)+1):
        t = tests[:k]
        if gcd(*(n for _,n in t))!=target: continue
        if all(gcd(*(n for l,n in t if l!=q))%q for q,_ in t):
            return t
    raise ValueError("insufficient reductions")


def model(t,i):
    a,b = COEFS[i-1]
    return (a*t,b*t*t,0)


def xmap(E,r,x,scale,shift):
    # X=(x+2f'(r)/(x-r)+4f(r)/(x-r)^2+shift)/scale^2.
    u = x-r
    c,d = 2*derivative(E,r),4*cubic(E,r)
    X = (x+Q(c,u)+Q(d,u*u)+shift)/(scale**2)
    dX = (1-Q(c,u*u)-Q(2*d,u**3))/(scale**2)
    return X,dX


def three(E,F,r,scale=1,shift=0):
    r,shift = Q(r),Q(shift)
    assert cubic(E,r)
    # The cleared identity has degree <=9, so ten distinct non-poles suffice.
    for x in [j for j in range(11) if j!=r][:10]:
        X,dX = xmap(E,r,Q(x),scale,shift)
        assert dX*dX*cubic(E,x)==scale**2*cubic(F,X)
    return cubic(E,r)


def vertical(E,F):
    a,b,c=E
    assert c==0 and b and F==(-2*a,a*a-4*b,0)
    for x in map(Q,range(1,11)):
        assert (1-b/x**2)**2*cubic(E,x)==cubic(F,x+a+b/x)
    assert invariants(E)[1]<0<invariants(F)[1]


def independent(E,P,U,tests):
    pts=[P,U,(0,0)]
    assert all(cubic(E,x)==y*y for x,y in pts)
    rows=[]
    for q,r in tests:
        assert prime(q) and q>2 and invariants(E)[1]%q and cubic(E,r)%q==0
        def bit(x):
            v=x-r if (x-r)%q else derivative(E,r)
            assert v%q
            return int(pow(v,(q-1)//2,q)!=1)
        rows.append([bit(x) for x,y in pts])
    assert all(any(sum(a*b for a,b in zip(v,row))%2 for row in rows)
               for v in product(range(2),repeat=3) if any(v))
    return ["".join(map(str,r)) for r in rows]


def sieve(E):
    a,b,c=E
    assert not c
    ds=sorted(prod(z) for z in product([1,-1],*[(1,q) for q in factors(b)]))
    if a*a<4*b: ds=[d for d in ds if d>0]
    for q in sorted(factors(14*b)):
        N=1024 if q==2 else 2401 if q==7 else q*q
        sq={x*x%N for x in range(N)}
        ds=[d for d in ds if any(((u*x*x+a)*x*x+v)%N in sq
                                 for u,v in [(d,b//d),(b//d,d)] for x in range(N))]
    return ds


def add(E,P,U):
    if P is None:return U
    if U is None:return P
    x,y=P
    z,w=U
    if x==z and y==-w:return None
    j=Q(derivative(E,x),2*y) if x==z else Q(y-w,x-z)
    l=j*j-E[0]-x-z
    k=j*(x-l)-y
    assert k*k==cubic(E,l)
    return l,k


def mod_nonzero(E,P,n,q):
    assert P is not None
    x,y=P
    assert x.denominator%q and y.denominator%q
    # Here n is small. Repeated rational addition followed by reduction
    # is exact. A finite integral result cannot reduce to infinity.
    def mul(k):
        if k==1:return P
        H=mul(k//2)
        J=add(E,H,H)
        return add(E,J,P) if k%2 else J
    W=mul(n)
    return W is not None and W[0].denominator%q!=0 and W[1].denominator%q!=0


def outgoing(t,E,F,P,U,left):
    r,s,w = (Q(16*t,3),3,Q(-112*t,3)) if left else (-4*t,1,56*t)
    v=three(E,F,r,s,w)
    assert v==(Q(12544,27) if left else -784)*t**3
    def image(P):
        X,dX=xmap(E,r,Q(P[0]),s,Q(w))
        Y=P[1]*dX/s
        assert cubic(F,X)==Y*Y
        return X,Y
    H,J=image(P),image(U)
    tests=[]
    for W,q in zip([H,J,add(F,H,J),add(F,H,(J[0],-J[1]))],
                   [11,11,11,17] if left else [5,5,5,53]):
        n=order(F,q)
        assert n%3==0 and mod_nonzero(F,W,n//3,q)
        tests.append([q,n])
    return tests


def grid(t):
    assert t%4==2 and prod(factors(t))==abs(t)
    C=[None]+[model(t,i) for i in range(1,7)]
    bad=sorted(factors(14*t))
    local_data=[local(E,bad) for E in C[1:]]
    assert local_data==ORDER[t]
    assert len({Q(v**3,d) for v,d in map(invariants,C[1:])})==6
    for i in (1,3,5):vertical(C[i],C[i+1])
    assert three(C[1],C[3],-4*t,1,8*t)==-16*t**3
    assert three(C[3],C[5],-4*t,1,56*t)==-784*t**3
    h,P,U,tests=WITNESSES[t]
    ds=[sieve(E) for E in C[1:3]]
    assert len(ds[0])*len(ds[1])==16
    out=dict(t=t,primes=bad,tamagawa=local_data,reductions=torsion(C[1],2),
             bits=independent(C[h],P,U,tests),sieves=ds)
    if t>0:
        assert all(prod(row)%3 for row in local_data)
        out["class_3_rank_at_most"]=fields(3*t)
        assert out["class_3_rank_at_most"]==int(t==32522)
    if t==32522:
        out["from_middle"]=[outgoing(t,C[3],C[i],P,U,i==1) for i in (1,5)]
    return out


def odd_example():
    A,M,F=[(-1,8,-16),(-1,-72,496),(-1,-7352,245104)]
    assert [local(E,[2,13]) for E in (A,M,F)]==[[4,1],[4,3],[4,1]]
    assert three(A,M,0)==-16 and three(M,F,-16)==-2704
    assert cubic(A,4)==8**2 and len({Q(c**3,d) for c,d in map(invariants,[A,M,F])})==3
    assert pow(-1,6,13)==pow(3,6,13)==1 and pow(-1,1,3)==2
    orders=torsion(A,1)
    assert orders==[(3,5),(5,9),(7,7)]
    return dict(example="208a",reductions=orders,point=[4,8])


def paper_checks():
    # Sections 2 and 10. The L4 calculation is homogeneous under twisting.
    E,F,G=(0,0,16),(0,0,-432),(0,-480,4048)
    assert three(E,F,0)==16 and three(E,G,-4)==-48
    c4,delta=invariants(G)
    assert Q(c4**3,delta)==-12288000
    assert [factors(invariants(H)[1])[3] for H in (E,F,G)]==[3,9,5]
    assert all((a*a-3*b)%7 for a,b in COEFS)
    a,b,c=model(182,1)
    assert (a,b,c)==(2002,1059968,0)
    trace=[]
    assert density(2,(-1,-a,-b,-c,1,0),trace=trace)==(7,1)
    assert trace==[[1,1],[0,2],[2,1],[0,1],[0,1],[0,1],[0,2],[4,0]]
    assert pow(-7*14**2,6,13)==12


def table_checks(row):
    # Test the actual printed lists, even though only bounds are required.
    expected={
        -22: ((19,22),['111','011','101'],[[1,2,11,22],[-7,-2,1,14]]),
        170: ((37,40),['011','001','101'],[[1,2],[-119,-34,-7,-2,1,14,17,238]]),
        182: ((19,22),['111','011','101'],[[1,2,7,14],[-14,-7,1,2]]),
        32522: ((43,52),['001','111','011'],[[1,2,161,322],[-322,-7,1,46]])
    }
    (q,n),bits,lists=expected[row["t"]]
    assert row["bits"]==bits and row["sieves"]==lists
    assert row["reductions"][0]==(3,6) and (q,n) in row["reductions"]
    assert gcd(6,n)==2 and n%3 and 6%q
    if row["t"]==32522:
        assert row["from_middle"]==[[[11,12]]*3+[[17,12]],[[5,6]]*3+[[53,60]]]


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return
    raise AssertionError("corrupted witness accepted")


def main():
    paper_checks()
    for t in WITNESSES:
        row=grid(t)
        table_checks(row)
        print(json.dumps(row),flush=True)
    print(json.dumps(odd_example()),flush=True)
    reject(three,model(182,1),model(182,3),-4*182,1,8*182+1)
    i,P,U,tests=WITNESSES[170]
    reject(independent,model(170,i),P,P,tests)
    N=NORMS[97566]
    saved=N.pop()
    try:reject(fields,97566)
    finally:N.append(saved)
    print("PASS: four six-curve families, one odd-rank example and three rejection tests.")


if __name__=="__main__":main()
