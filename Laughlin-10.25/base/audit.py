"""Exact cross-check of the changes of variables, without using a solver.
Construct four-body expressions first in X,Y,Z, then change basis.
For the front, use elementary symmetric polynomials in a-z and a-w."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from math import comb
from functools import cache
from fractions import Fraction as Q
from collections import defaultdict
import check as J,front as F
from modes import check,null_basis

def mul(P,Q):
    H=defaultdict(int)
    for (i,j),x in P.items():
        for (k,l),y in Q.items():H[i+k,j+l]+=x*y
    return {k:x for k,x in H.items() if x}
# Z is dehomogenized to 1. The key (i,j) indicates X^i Y^j.
@cache
def raw(l,r,s):
    if l:return mul(raw(l-1,r,s),{(1,0):2,(0,1):1,(0,0):1})
    if r:return mul(raw(l,r-1,s),{(1,0):2,(0,1):-1,(0,0):-1})
    if s:return mul(raw(l,r,s-1),{(0,1):2,(0,0):-2})
    return {(0,0):1}

@cache
def prod(L):
    v=[1]
    for b,c,n in L:
        for _ in range(n):
            v=[x*b+y*c for x,y in zip(v+[0],[0]+v)]
    return v
def jet():
    n=0;count=0
    for q in (2,3):
        for i in range(6):
            T=q+i
            for m in range(T+1):
                check(prod(((-1,1,m),(1,2,T-m)))[q]==J.pp(q,i,m));count+=1
            for k in range(6):
                for d in range(T+k+1):
                    for j in range(d//2+1):
                        h=raw(T+k-d,d-2*j,2*j)
                        for m in range(T+1):
                            z=sum(h.get((a,T-a),0)*prod(((1,1,a),(1,-2,T-a)))[m] for a in range(T+1))
                            check(Q(z,3**T)==J.W(q,i,k,m,d)[j]);n+=1
    print('PASS   three-body coefficients',count,'four-body coefficients',n)
def dimensions():
    # Basis (a-z)^r (a-w)^r (z-w)^2 e1^(l-2j) e2^j.
    # A=a-z, 4(a-w)=A+B. Constants can be dropped columnwise.
    for r in [1,3]:
        F.R=r;F.space.cache_clear();total=0
        for d in range(47):
            l=d-2*r-2
            H=[]
            for j in range(l//2+1):
                t=r+j
                P=[0]*t+prod(((1,1,t),(1,-3,2),(1,5,l-2*j)))
                check(len(P)==d+1)
                H.append(P)
            # Each e2^j increases the leading power of A by one.
            K=null_basis([{i:h[2] for i,h in enumerate(H)}],len(H))
            W=F.space(d)
            check(len(K)==len(W));total+=len(K)
            for v in W:
                P=[v.get(i,0) for i in range(d+1)]
                # Triangular reduction verifies membership in the span.
                for i,h in enumerate(H):
                    a=Q(P[r+i],h[r+i])
                    P=[x-a*y for x,y in zip(P,h)]
                check(not any(P))
        print('PASS   symmetric basis through d=46, vanishing order',r,'dimension',total)
def front():
    n=0
    for d in range(47):
        for r in range(d+1):
            # Coefficients for (U-T)^(r+1)(U+5T)^(d-r).
            a=prod(((1,-1,r+1),(1,5,d-r)))
            for m,x in enumerate(a):
                check(J.mix(r+1,d-r,-1,5,m)==x);n+=1
    print('PASS   insertion coefficients',n)
if __name__=='__main__':
    jet();dimensions();front()
