"""Exact checks, using only Python's standard library. No numerical optimizer."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from modes import Q,fac,prod,lcm,gcd,comb,Counter,defaultdict,check,null_basis,positive,exp_lo
from functools import lru_cache
from itertools import combinations
from math import isqrt

def words(J,w=()):
    yield w
    s=len(w)+1
    for j in range(max(w[-1] if w else R,s*s+(1 if R==1 else 2)*s-(R==1)-sum(w)),J+1):
        yield from words(J,w+(j,))

def restrict(A,V):
    if not V:return 0
    den=lcm(*(z.denominator for row in A for z in row))
    H=[[int(z*den) for z in row] for row in A]
    AV=[[sum(row[j]*x for j,x in u.items()) for row in H] for u in V]
    return positive([[sum(row[j]*x for j,x in u.items()) for u in V] for row in AV])

def local(W,J,w,M):
    # Tensor coefficients divided by sqrt(prod j!). Pair weights absorb both
    # factorials on both sides. Work with integer-scaled weights throughout.
    N=len(W); r=len(W[0])
    A=[[0]*N for _ in W]; rows=defaultdict(dict); pairs=defaultdict(dict)
    def mult(u):
        return fac(len(u))*prod(fac(i) for i in u)//prod(fac(n) for n in Counter(u).values())
    for a,u in enumerate(W):
        A[a][a]=mult(u)*(w[0]-sum(w[j] for j in u))
        for j,k in combinations(range(r),2):
            z=u[:j]+u[j+1:k]+u[k+1:]
            t=u[j]+u[k]
            if t<=J+R:rows[z][a]=1+(u[j]!=u[k])
            pairs[t,z][u[j]]=a
    for (t,z),C in pairs.items():
        c=r*(r-1)*mult(z)
        for j,a in C.items():
            for k,b in C.items():A[a][b]-=c*M[t,min(j,k),max(j,k)]
    return restrict(A,null_basis(list(rows.values()),N))

@lru_cache(None)
def mix(a,b,p,q,i):
    # [x^i y^(a+b-i)] (y+p x)^a (y+q x)^b
    return sum(comb(a,k)*comb(b,i-k)*p**k*q**(i-k) for k in range(max(0,i-b),min(i,a)+1))

@lru_cache(None)
def space(d):
    if d<3:return [] # (a-z)(a-w)(z-w)^2 already has degree four
    # P(A,B) = sum_r p_r A^r B^(d-r), A=a-z, B=3a+z-4w.
    rows=([{1:1}] if R==3 else [])+[{0:1},{2:1},{r:3**(d-r) for r in range(d+1)}]
    for i in range(d+1):
        rows.append({r:sum(comb(r,k)*comb(d-r,i-k)*15**(i-k)*(-1)**(d-r-i+k)
                    for k in range(max(0,i+r-d),min(i,r)+1))-4**d*(i==r) for r in range(d+1)})
    return null_basis(rows,d+1)

def poly(V,z):return [sum(z[r]*v for r,v in u.items()) for u in V]
def outer(A,z,k,y=None):
    if not k:return
    if y is None:y=z
    for i,a in enumerate(z):
        if a:
            c=k*a
            for j,b in enumerate(y):
                if b:A[i][j]+=c*b


def cost(m,b):
    return (b[m] if m<len(b) else 6)*Q(1,2**m)
def angle(d,J,b,M,aux,scale,eps):
    V=space(d); n=len(V)
    if not n:return 0
    A=[[Q(0) for _ in V] for _ in V]
    # Use ordinary monomials throughout. The raw norm of a coefficient is D_r.
    for r in range(d+1):
        l=d-r
        D=fac(r)*fac(l)*Q(4,3)**r*20**l
        z=[u.get(r,0) for u in V]
        lam=sum(Q(c*comb(j,l)*4**(j-l),scale*5**j) for j,c in aux[r] if j>=l)
        outer(A,z,(eps*Q('.95')**d+lam)*D)
    # Center lift of local annihilation pairs. A=-z, B=z-4w.
    for t in range(d,2*J+1):
        Z={}
        for j in range(max(R,t-J),t//2+1):
            h=[(-1)**r*sum(comb(d-r,i)*(-4)**(d-r-i)*comb(t-d,j-r-i)
               for i in range(max(0,j-r-t+d),min(d-r,j-r)+1)) for r in range(d+1)]
            Z[j]=poly(V,h)
        for j,z in Z.items():
            for k,y in Z.items():
                outer(A,z,Q(M[t,min(j,k),max(j,k)],scale*5**(t-d)*fac(t-d)),y)
    # F=(4/3)(x-z)P, with x-z=(U-T)/3 and B=2(U+5T)/3.
    for m in range(2,d+2):
        j=d+1-m
        z=poly(V,[mix(r+1,d-r,-1,5,m)*3**(d-r) for r in range(d+1)])
        h=Q(4,9)**2*Q(2,9)**(2*d)*fac(m)*fac(j)*Q(3,2)**m*Q(15,2)**j
        outer(A,z,-Q(5,4)*cost(m,b)*h)
    return restrict(A,[{i:1} for i in range(n)])


def main(cfg):
    global R
    R=cfg['R'];check(R in (1,3));space.cache_clear()
    J=cfg['J']; w=cfg['w']; scale=cfg['scale']
    M={(t,j,k):v for t,j,k,v in cfg['pair']}
    aux=defaultdict(list)
    for r,j,c in cfg['aux']:
        check(r in range(R,15) and r!=2 and j>=0 and c>=0)
        aux[r].append((j,c))
    check(J in (9,10) and scale>0 and len(w)==J+1)
    check(all(t>=2*R+2 and max(t-J,R)<=j<=k<=t//2 for t,j,k in M))
    check(len(M)==len(cfg["pair"]))
    check(0<w[0]<scale and max(map(abs,w))<=2*scale)
    check(all(v*v<=4*scale**2*fac(j)*fac(t-j)*fac(k)*fac(t-k) for (t,j,k),v in M.items()))
    B=defaultdict(list)
    for u in words(J):
        if u:B[len(u),sum(u)].append(u)
    check(max(r for r,d in B)<=9)
    count=sum(local(W,J,w,M) for W in B.values())
    print('local',len(B),'blocks',sum(map(len,B.values())),'words',count,'pivots',flush=True)
    tail=0;a=Q(cfg['scalar'],scale)
    for r in range(R,15):
        if r==2:continue
        charge=Q('1.000000001')*sum(Q(c,scale) for j,c in aux[r])
        if r>J:
            tail+=charge*Q('1.000000001')*fac(r)*Q(2719,1000*r)**r
            continue
        demand=-Q(cfg.get('eta',0))*(r==1)+Q(4,3)*(4*a*(r+1)-(1-8*r)*(-1)**r)/3**(r+1)
        supply=sum(Q(w[j]*comb(j,r)*3**r,scale*4**j) for j in range(r,J+1))
        check(charge+demand<=supply)
    print('cap',float(Q(w[0],scale)),'aux_tail',float(tail),flush=True)
    b=[Q(i,scale) for i in cfg['cost']]
    eps=Q(cfg.get('slack','0.000002'))
    count=0
    for d in range(0,47):
        try:count+=angle(d,J,b,M,aux,scale,eps)
        except ArithmeticError:
            print('FAILED degree',d,flush=True);raise
    print('angular',count,'pivots',flush=True)
    return Q(w[0],scale)+tail,a,max([6]+list(map(abs,b))),J
if __name__=='__main__':
    for path in sys.argv[1:]:print(main(json.load(open(path))))
