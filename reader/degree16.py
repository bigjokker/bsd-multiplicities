"""Exact finite checks for the degree-16 family. Use Python >=3.10, assertions on.
Run without arguments for the proof in the text. With --all check fifteen witnesses.
The only arithmetic inputs for the latter are rational points and test primes.
"""
import json,sys
from pathlib import Path
from math import isqrt,prod
from itertools import product
from fractions import Fraction as Q
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from verify import add,cubic,derivative,density,factors,invariants,order,prime,reject

ARROWS=(('M','L',0),('M','R',25),('L','Ls',-81),('L','Lm',-1),('R','Rm',4),('R','Rl',64))
COEF={'M':(-41,400),'L':(82,81),'R':(-68,256),'Ls':(322,1),'Lm':(-158,6561),'Rm':(112,4096),'Rl':(-248,16)}
SCALE={'M':1,'L':1,'R':2,'Ls':1,'Lm':1,'Rm':4,'Rl':2}

LEAVES=['Ls','Lm','Rm','Rl']

def model(k,D):
    a,b=COEF[k]
    return (a*D,b*D*D,0)

def local(k,D):
    return counts(model(k,D),SCALE[k],sorted(factors(10*D)))

def counts(E,u,primes):
    assert E[0]%u**2==0 and E[1]%u**4==0
    a,b,c=F=E[0]//u**2,E[1]//u**4,0
    c4,delta=invariants(F)
    assert sorted(factors(delta))==primes
    for q,e in factors(delta).items():
        if c4%q**4 or e<12 or (q==2 and c4%128==64):continue
        assert q==2
        assert not any(derivative(F,r)%2==0 and cubic(F,r)%16==0 and
                       (a+3*r)%4 in (0,1) for r in range(16))
    ans=[]
    for q in primes:
        s,t=density(q,(-1,-a,-b,0,1,0))
        assert (s+1)%(t+1)==0
        ans.append((s+1)//(t+1))
    return ans

def square(n):
    return n>=0 and isqrt(n)**2==n

def two_torsion(E):
    a,b,_=E
    disc=a*a-4*b
    xs=[0]
    if square(disc):
        xs+=[(-a+s*isqrt(disc))//2 for s in [-1,1]]
    for x in xs:
        assert cubic(E,x)==0
        B=derivative(E,x)
        if square(B):
            assert all(not square(3*x+a+s*2*isqrt(B)) for s in [-1,1])
    return len(xs)+1

def sieve(k,D,moduli):
    a,b,_=model(k,D)
    ds=sorted(prod(xs) for xs in product((1,-1),*[(1,p) for p in factors(b)]))
    if a*a<4*b or (a<0 and b>0):ds=[d for d in ds if d>0]
    for n in moduli:
        sq={x*x%n for x in range(n)}
        ds=[d for d in ds if any(((u*x*x+a)*x*x+v)%n in sq
                 for u,v in ((d,b//d),(b//d,d)) for x in range(n))]
    return ds

def torsion_example():
    u,v,w,z=[n*n for n in (81,1,50,32)]
    pairs=[(4*u-2*v,v*v),(4*v-2*u,u*u),(2*w-4*z,w*w),(2*z-4*w,z*z)]
    ans=[]
    for (a,b),s in zip(pairs,(1,1,2,4)):
        E=a*410,b*410**2,0
        ans.append(counts(E,s,[2,3,5,41]))
        assert not square(a*a-4*b)
    assert ans==[[4,2,4,4],[2,2,4,4],[2,2,4,4],[4,2,4,4]]
    assert [any(square(410*(a+sg*2*isqrt(b))) for sg in (1,-1)) for a,b in pairs]==[True,False,False,False]
    print('D 410 torsion exception',ans)

def proof(D):
    assert D in (129,1281)
    V={k:model(k,D) for k in COEF}
    assert [(V[k][0]//D+3*r,derivative(V[k],D*r)//(D*D))
            for k,r in [('M',25),('L',0),('R',64)]]==[(34,225),(82,81),(124,3840)]
    for a,b in [(34,225),(82,81),(124,3840),*(COEF[k] for k in LEAVES)]:
        if square(b):
            for sign in (-1,1):
                assert set(factors(a+sign*2*isqrt(b)))<={2,3,5}
    assert len({Q(c**3,d) for c,d in map(invariants,V.values())})==7
    assert [two_torsion(E) for E in V.values()]==[4,4,4,2,2,2,2]
    # Compute ratios to M using the quotient at each translated root.
    periods={'M':Q(1)}
    for x,y,r0 in ARROWS:
        E,r=V[x],r0*D
        assert not cubic(E,r)
        a,b=3*r+E[0],derivative(E,r)
        assert (-2*a,a*a-4*b,0)==V[y]
        periods[y]=periods[x]*Q(SCALE[y],SCALE[x])*(1 if a<0 and b>0 else Q(1,2))
    assert list(periods.values())==[1,1,1,1,Q(1,2),1,Q(1,2)]
    ct={k:local(k,D) for k in V}
    extra=[] if D==129 else [4]
    assert list(ct.values())==[w+extra for w in
        [[4,4,4,4],[4,4,2,4],[4,4,2,4],[4,2,1,2],[2,4,1,4],[4,2,1,2],[2,4,1,4]]]
    C={k:periods[k]*prod(ct[k]) for k in V}
    assert [C[k]/C['M'] for k in V]==[1,Q(1,2),Q(1,2)]+[Q(1,16)]*4
    moduli=[32,27,25]+([] if D==129 else [49,3721])
    ds=[sieve(y,D,moduli) for x,y,r in ARROWS]
    assert ds==[([-D,-1,1,D] if D==129 else [-D,-1,1]),[1,D],[1,D] if D==129 else [1],
                [1,D] if D==129 else [1],[1],[1,D]]
    print('D',D,'local',ct)
    print('D',D,'quartic survivors',ds)
    if D==129:
        assert sieve('Rm',129,[27])==[1,43] and sieve('Rm',129,[25])==[1,6,86,129]
        assert [order(V['M'],q) for q in (7,17)]==[8,20]
        assert 129*(1-248*16+16*256)==129**2
        # Lm discriminant test, and Rl root (8+2 sqrt(15))^2=124+32 sqrt(15).
        assert 79**2+5*8**2==6561 and 124**2-15*32**2==16
        for n in (43,67):
            assert n%8==3 and n%3==1 and n%5 in (2,3)
            assert [pow(d,(n-1)//2,n) for d in (-1,3,5,15)]==[n-1,n-1,n-1,1]
        for r,k,k1 in ((1,1,1),(1,2,1),(0,1,1),(0,1,2)):
            # m=k, kernel=k1. Recover order of S_target modulo h(S_source).
            dual=2**(1-r)*k*k*k1
            assert dual*k1//(2**(1-r))==(k*k1)**2

def image(E,F,P,r):
    assert cubic(E,r)==0
    a,b=E[0]+3*r,derivative(E,r)
    assert F==(-2*a,a*a-4*b,0)
    x,y=P[0]-r,P[1]
    X,Y=x+a+b/x,y*(1-b/x**2)
    assert Y*Y==cubic(F,X)
    return X,Y

def primitive(E,P,q):
    # Reduction of P and P+(0,0) must both be outside 2E(F_q).
    assert prime(q) and q>2 and invariants(E)[1]%q
    xs=set()
    sq={j*j%q for j in range(1,q)}
    for x in range(q):
        h=cubic(E,x)%q
        if h in sq:xs.add((x*x-E[1])**2*pow(4*h,-1,q)%q)
    for x,y in (P,add(E,P,(0,0))):
        assert x.denominator%q and x.numerator*pow(x.denominator,-1,q)%q not in xs

def points(D,P,H,tests):
    P,H=tuple(map(Q,P)),tuple(map(Q,H))
    V={k:model(k,D) for k in COEF}
    assert two_torsion(V['M'])==4 and P[1] and P[1]**2==cubic(V['M'],P[0])
    assert H[1]**2==cubic(V['Rl'],H[0])
    # On the last leaf, H maps to the nontrivial class D.
    assert square((H[0]/D).numerator) and square((H[0]/D).denominator)
    I={'M':P}
    for x,y,r in ARROWS:
        I[y]=image(V[x],V[y],I[x],r*D)
    # Each image is equal to a primitive point or its double. Once rank
    # one is proved, the first primitive image makes P primitive too.
    raw=dict(I)
    I['Rl']=H
    indices={}
    assert len(tests)==4
    for k,q in zip(LEAVES,tests):
        assert two_torsion(V[k])==2
        primitive(V[k],I[k],q)
        if raw[k]==I[k]:
            indices[k]=1
        else:
            assert raw[k]==add(V[k],I[k],I[k])
            indices[k]=2
    # A length-two path to a left leaf has degree 4. Its reverse free
    # index times the outward index is 4 in rank one.
    cross=[(4//indices[x])*indices[y] for x,y in [('Ls','Rm'),('Lm','Rl')]]
    assert list(indices.values())==[1,1,1,2] and cross==[4,8]
    print('D',D,'rank-one indices from M',list(indices.values()),'cross',cross)
    return I

def main():
    torsion_example()
    proof(129)
    row=[129,[3240,7560],['129/16','-16641/64'],[29,29,19,7]]
    I=points(*row)
    reject(points,129,[3240,7561],*row[2:])
    reject(points,129,row[1],I['Ls'],row[3])
    E=model('Rl',129)
    reject(primitive,E,add(E,I['Rl'],I['Rl']),7)
    if sys.argv[1:]==['--all']:
        proof(1281)
        records=json.loads((ROOT/'points.json').read_text(encoding='utf-8'))
        from residues import family,graph
        assert [x[0] for x in records]==[129,201,489,849,921,1281,1569,1641,1929,2361,2649,2721,3369,4881,985089]
        for d,p,h,qs in records:
            f=factors(d)
            assert prod(f)==d and 3 in f
            spec=family([q for q in f if q!=3])
            assert spec and graph(*spec)[1]==[1]
            if d!=129:points(d,p,h,qs)
    else:assert not sys.argv[1:]
    print('PASS: exact local and point calculations, including three rejection tests.')

if __name__=='__main__':main()
