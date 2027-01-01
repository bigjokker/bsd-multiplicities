"""Exact Q_2 and real calculations on the T8 parametrization. No database."""
from sage.all import pari
from itertools import product
from math import gcd
from collections import Counter
import json
pari.default("nbthreads",1)


def two(A,B,r):
    assert r*(r*r+A*r+B)==0
    a,b=A+3*r,B+2*A*r+3*r*r
    assert b
    return [-2*a,a*a-4*b]


def models(a,b,c,D):
    assert a>0 and b>0 and a*a+b*b==c*c and gcd(a,b)==1
    M=[-D*(a*a+c*c), D*D*a*a*c*c]
    L=two(*M,0)
    R=two(*M,D*c*c)
    return [M,L,R,two(*M,D*a*a),two(*L,-D*(c+a)**2),two(*L,-D*(c-a)**2),
            two(*R,D*(c-b)**2),two(*R,D*(c+b)**2)]


def signature(a,b,c,D):
    ans=[]
    for (A,B),k in zip(models(a,b,c,D),[2,2,1,1,2,1,0,0]):
        E=pari.ellinit([0,A,0,B,0])
        red=pari.elllocalred(E,2)
        u=int(red[2][0])
        assert u>0 and u&(u-1)==0
        ans.append((k+u.bit_length()-1,int(red[3]),int(red[1])))
    return ans


def v(n):
    return (n&-n).bit_length()-1


def main(N=24):
    patterns={}
    totals=Counter()
    for m in range(2,N+1):
        for n in range(1,m):
            if (n+m)%2==0 or gcd(n,m)!=1:continue
            for a,b in [(m*m-n*n,2*m*n),(2*m*n,m*m-n*n)]:
                for D in [1,3,5,7,2,6,10,14]:
                    c=m*m+n*n
                    A=signature(a,b,c,D)
                    S=tuple(x[:2] for x in A)
                    key=tuple(k for k,t in S)
                    stats=tuple(max(Counter(s).values()) for s in [key[4:],S[4:],S[3:]])
                    totals[stats]+=1
                    short=tuple((k,t) for k,t in S[4:])
                    P=patterns.setdefault((key,short),dict(data=[a,b,c,D],sig=A,stats=stats,obs=set()))
                    P['obs'].add((v(a),v(b),D))
    for z in patterns.values():
        z['obs']=sorted(z['obs'])
        print(json.dumps(z))
    print(json.dumps(dict(count=sum(totals.values()),patterns=len(patterns),stats=list(totals.items()))))


if __name__=="__main__":main()
