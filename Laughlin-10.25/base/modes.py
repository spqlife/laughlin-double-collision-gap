"""Ten local modes. Exact integer elimination and rational tails. Standard library only."""
from math import factorial as fac, comb, gcd, prod, lcm
from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import combinations
def check(t):
    if not t:raise ArithmeticError('certificate failed')
def exp_lo(x):return sum(Q(x)**i/fac(i) for i in range(121))
def null_basis(rows,N):
    # Row echelon over Q with sparse rows. Free columns give a complete basis.
    piv={}
    for row in rows:
        a={j:Q(k) for j,k in row.items() if k}
        while a:
            p=min(a); z=a[p]
            if p not in piv:
                piv[p]={i:y/z for i,y in a.items()}
                break
            for i,r in piv[p].items():
                v=a.get(i,0)-z*r
                if v:a[i]=v
                else:a.pop(i,None)
    V=[]
    for k in range(N):
        if k in piv:continue
        x={k:Q(1)}
        for p in sorted(piv,reverse=True):
            val=-sum(x.get(i,0)*a for i,a in piv[p].items())
            if val:x[p]=val
        den=lcm(*(y.denominator for y in x.values()))
        x={i:int(y*den) for i,y in x.items()}
        check(all(sum(x.get(i,0)*c for i,c in row.items())==0 for row in rows))
        V.append(x)
    check(len(piv)+len(V)==N)
    return V

def positive(A):
    n=len(A)
    check(all(len(row)==n and all(x==A[j][i] for j,x in enumerate(row)) for i,row in enumerate(A)))
    # Scale each column by a positive constant before exact elimination.
    for j in range(n):
        d=gcd(*(abs(row[j]) for row in A))
        check(d>0)
        for row in A:row[j]//=d
    last=1
    for k in range(n):
        p=A[k][k]
        if p<=0:raise ArithmeticError(('nonpositive',k,p))
        for i in range(k+1,n):
            for j in range(k+1,n):
                A[i][j],rem=divmod(p*A[i][j]-A[i][k]*A[k][j],last)
                check(rem==0)
        last=p
    return n

