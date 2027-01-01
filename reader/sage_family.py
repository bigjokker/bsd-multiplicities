"""Optional independent Sage check. Generate the sample via the reduced Laplacian,
then force all six kernels in Sage's local descent. Print one JSON line per result."""
import json
from ctypes import sizeof, c_ulong
from pathlib import Path
from sage.all import ZZ, GF, matrix, pari
from sage.schemes.elliptic_curves.descent_two_isogeny import two_descent_by_two_isogeny_work as descent
if not __debug__:raise SystemExit("Enable assertions")
pari.default('nbthreads',1)
pari.setrand(34)
root=Path(__file__).resolve().parent

def allowed(D):
    if D%24!=9:return False
    V=(D//3).prime_divisors()
    P=[a for a in V if a%12==7 and a%5 in [2,3]]
    Q=[a for a in V if a%12==1 and a%5 in [1,4]]
    if len(P)!=1 or len(Q)+1!=len(V):return False
    def edge(a,b):
        return int(a!=b and b.kronecker(a)==-1)
    lap=matrix(GF(2),len(Q),len(Q),lambda i,j:
               sum(edge(Q[i],z) for z in V) if i==j else edge(Q[i],Q[j]))
    return lap.rank()==len(Q)

def sample():
    ds={}
    for t in range(4,10001):
        F=ZZ(16*t**4-248*t*t+1)
        D=F.squarefree_part()
        if not allowed(D):continue
        w=(F//D).sqrtrem()[0]
        E=pari.ellinit([0,-248*D,0,16*D**2,0])
        P=[D/t**2,D**2*w/t**3]
        assert pari.ellisoncurve(E,P) and not pari.ellorder(E,P)
        assert D not in ds
        ds[D]=[t,int(w)]
    assert len(ds)==308
    for d,p,q,tests in json.loads((root/'points.json').read_text()):
        D=ZZ(d)
        assert allowed(D)
        assert not pari.ellorder(pari.ellinit([0,-41*D,0,400*D**2,0]),[pari(z) for z in p])
        ds.setdefault(D,None)
    assert len(ds)==320
    return ds

def one(D):
    # Translated source coefficients, in order L, R, Ls, Lm, Rm, Rl.
    arrows=[(-41,400),(34,225),(-161,6480),(79,-80),(-56,-240),(124,3840)]
    h=[];dual=[]
    for a,b in arrows:
        # Work on the target with its specified dual root 0. Its linear
        # coefficient is positive. The quotient is the source scaled by 2.
        # The large-input path in Sage 10.9 can lose a negative input sign.
        _,n,_,m=descent(-2*a*D,(a*a-4*b)*D**2,selmer_only=1,proof=1)
        if b>0 or max(-b,a*a-4*b)*D**2 < 2**(8*sizeof(c_ulong)):
            _,v,_,u=descent(a*D,b*D**2,selmer_only=1,proof=1)
            assert (v,u)==(m,n)
        h.append(int(n));dual.append(int(m))
    assert h==[2,2,1,1,1,2] and dual==[4,4,8,8,8,16],(D,h,dual)
    M=pari.ellinit([0,-41*D,0,400*D**2,0])
    assert pari.ellrootno(M)==-1
    expected=[[4,4,4],[4,4,2],[4,4,2],[4,2,1],[2,4,1],[4,2,1],[2,4,1]]
    for j,z in enumerate([(-41,400)]+[(-2*a,a*a-4*b) for a,b in arrows]):
        a,b=z
        E=pari.ellinit([0,a*D,0,b*D*D,0])
        primes=(10*D).prime_divisors()
        cs=[int(pari.elllocalred(E,q)[3]) for q in primes]
        assert cs[:3]==expected[j]
        for q,c in zip(primes[3:],cs[3:]):
            assert c==(2 if q%4==3 and j in (3,5) else 4)
    return h,dual

if __name__=='__main__':
    ds=sample()
    for d in sorted(ds):
        h,f=one(d)
        print(json.dumps([int(d),ds[d],h,f]),flush=True)
