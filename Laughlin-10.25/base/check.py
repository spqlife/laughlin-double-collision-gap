"""Integer/rational verification of the joint squares. Standard library only."""
from pathlib import Path
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from front import *
from functools import cache
def zero(n):return [[Q(0) for _ in range(n)] for _ in range(n)]
def ok(A,name):
    try:return restrict(A,[{i:1} for i in range(len(A))])
    except ArithmeticError:
        print('FAIL',name,[[float(x) for x in r] for r in A][:2]);raise
def scale2(A,s):return [[Q(v,s) for v in row] for row in A]
def plus(A,B,c=1):
    for i,row in enumerate(B):
        for j,x in enumerate(row):A[i][j]+=x*c
@cache
def pp(q,i,m):
    T=q+i
    return sum(comb(m,r)*(-1)**r*comb(T-m,i-r)*2**(T-m-i+r) for r in range(max(0,m-q),min(m,i)+1))
@cache
def W(q,i,k,m,d):
    l=q+i+k-d
    out=[]
    for j in range(d//2+1):
        z=mix(d-2*j,2*j,4,-2,m)
        a=mix(d-m,l,-3,1,k) if d>=m else 0
        out.append(Q(z*a*4**j,3**d))
    return out
def allowed(d,f):
    rows=[{i:(d-3*i)*4**i for i in range(d//2+1)}]
    if f or d%2:rows.append({0:1})
    if f:rows.append({i:4**i for i in range(d//2+1)})
    return null_basis(rows,d//2+1)
def testjoint(cfg):
    J,I,den=cfg['J'],cfg['I'],cfg['scale']; check(den>0 and 0<=I<=5)
    z=Q(1,10**9)
    c=cfg['cost'];check(len(c)==19 and c[:2]==[0,0])
    a=Q(cfg['scalar'],den)
    M=zero(2);M[0][0]=1-z-Q('.0026');M[0][1]=M[1][0]=-1;M[1][1]=a-Q('.00005')
    B=[zero(2) for m in range(25)]
    for m,A in enumerate(B):
        A[0][0]=3*Q(-1,2)**m
        A[1][1]=Q(3,2**(m+1))*(Q(c[m],den) if m<len(c) else 6)
    L=max(int(q)+2*I for q in cfg['jets'])
    check(L<=13)
    D=[zero(2*(d//2+1)) for d in range(L+1)]
    four=[(1-Q('.0009'))*(1-sum(Q(25)**i/fac(i) for i in range(d+1))/exp_lo(25)) for d in range(38)]
    n=0
    for j,H in cfg['occ'].items():
        check(str(int(j))==j); j=int(j);check(0<=j<=37 and len(H)==2);n+=ok(H,'occ')
        C=scale2(H,den)
        C[0][0]+=Q('.00001'); plus(M,C,-(1+z))
        for m in range(min(j,24)+1):plus(B[m],C,Q(comb(j,m)*2**(j-m),3**j))
        for d in range(j+1):
            four[d]-=Q(comb(j,d),2**(j+1))/(1-z)*C[0][0]
    for d,x in enumerate(four):
        if d<=L:D[d][0][0]+=x*4**d*fac(d)
        elif d%2==0:check(x>=0)
    for q,A in cfg['jets'].items():
        check(str(int(q))==q); q=int(q);check(q>=0);G=scale2(A,den)
        labels=[(a,-1,-1) for a in range(2)]+[(a,i,m) for i in range(I+1) for m in range(q+i+1) if m!=1 for a in range(2) if a==0 or m>=2]
        check(len(labels)==len(A));n+=ok(A,'jet')
        for U,(r,i,m) in enumerate(labels):
            for V,(s,k,h) in enumerate(labels):
                g=G[U][V]
                if i==k==-1:M[r][s]-=g*Q(2**q,fac(q));continue
                if min(i,k)==-1 or (i==k and m==h):
                    j=max(i,k);b=max(m,h);T=q+j
                    w=Q(fac(j)*2**b,3**T*fac(b)*fac(T-b))
                    B[b][r][s]-=g*w*(pp(q,j,b) if min(i,k)==-1 else 1+(I+1)*z)
                if min(i,k)<0:continue
                for d in range(q+i+k+1):
                    l=q+i+k-d;dd=d//2+1
                    u=W(q,i,k,m,d);v=W(q,k,i,h,d)
                    w=-g*Q(fac(i)*fac(k),4**l*fac(l))
                    for j,x in enumerate(u):
                        if not x:continue
                        for b,y in enumerate(v):
                            if y:D[d][r*dd+j][s*dd+b]+=x*y*w
    print('joint grams',n,flush=True)
    ok(M,'mass');check(B[0][0][0]>0)
    for m in range(2,25):ok(B[m],('mode',m))
    print('mass and angular through 24 PASS',flush=True)
    eps=Q('.0000015')
    n=0
    for d,A in enumerate(D):
        dd=d//2+1
        for i in range(2*dd):
            j=i%dd
            A[i][i]+=eps*4**(d+j)*fac(d-2*j)*fac(2*j)
        V=allowed(d,0)+[{j+dd:x for j,x in row.items()} for row in allowed(d,1)]
        try:n+=restrict(A,V)
        except ArithmeticError:
            print('failed degree',d,float(A[0][0]));raise
    print('four-body through',L,'pivots',n,flush=True)
if __name__=='__main__':
    for path in sys.argv[1:]:
        print(path);testjoint(json.load(open(path)))
