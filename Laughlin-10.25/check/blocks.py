"""Physical jet certificates. All comparisons use exact integers or fractions."""
from pathlib import Path
import json,sys
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'base'))
from modes import Q,fac,comb,check,null_basis,exp_lo,positive
from front import mix,restrict
xi=Q('1e-9')
kap=1+xi
def zeros(n):
    return [[0]*n for _ in range(n)]
def strict(M,tag):
    try:
        return restrict(M,[{j:1} for j in range(len(M))])
    except ArithmeticError:
        raise ArithmeticError(('Failed',tag)) from None
def kernel(d,a):
    n=1+d//2
    rows=[{j:(d-3*j)*4**j for j in range(n)}]
    if a or d%2:rows.append({0:1})
    if a:rows.append({j:4**j for j in range(n)})
    return null_basis(rows,n)
@cache
def vector(q,i,k,m,d):
    # [R^m Z^k] after setting S=1, times 3^d.
    l=q+i+k-d
    b=mix(d-m,l,-3,1,k) if d>=m else 0
    return [mix(d-2*j,2*j,4,-2,m)*4**j*b for j in range(1+d//2)]
def add(A,B,s):
    for a,row in enumerate(B):
        for b,x in enumerate(row):
            A[a][b]+=x*s
def inspect(path,cu,gamma,eps,chi=None,cf=None,costscale=1):
    A=1 if chi is None else 2
    cfg=json.loads(Path(path).read_text())
    I,N=cfg['I'],cfg['scale']
    jets=cfg['jets']
    L=max(map(int,jets))+2*I
    print('Verifying',Path(path).name,'with I =',I,'L =',L,flush=True)
    check(0<=I<=9 and N==10**22 and L<=23 and all(str(int(q))==q and int(q)>=0 for q in jets))
    check(set(cfg['occ'])==set(map(str,range(38))))
    mass=[[cu]] if A==1 else [[cu,-chi],[-chi,cf]]
    c=json.loads((here.parent/'base'/'complete.json').read_text())['cost']
    B=[zeros(A) for m in range(25)]
    for m,M in enumerate(B):
        M[0][0]=3*Q(-1,2)**m
        if A==2:M[1][1]=Q(3,2**(m+1))*(Q(c[m],10**15) if m<len(c) else 6)*costscale
    check(costscale>=0)
    inv=1/exp_lo(25)
    disk=[(1-gamma)*(1-inv*sum(Q(25)**i/fac(i) for i in range(d+1))) for d in range(38)]
    np=0
    for j in range(38):
        O=cfg['occ'][str(j)]
        if A==1 and type(O)==int:O=[[O]]
        check(len(O)==A and all(len(r)==A and all(type(x)==int for x in r) for r in O))
        np+=strict(O,('O',j))
        add(mass,O,-kap/N)
        for m in range(min(j,24)+1):
            add(B[m],O,Q(comb(j,m)*2**(j-m),3**j*N))
        for d in range(j+1):
            disk[d]-=Q(comb(j,d)*O[0][0],2**(j+1)*N)/(1-xi)
    check(all(disk[d]>0 for d in range(L+1,38) if not d%2))
    # Store uncontracted terms as integers with a single denominator per d.
    H=[zeros(A*(d//2+1)) for d in range(L+1)]
    for qstr,G in jets.items():
        q=int(qstr)
        labels=[(a,-1,-1) for a in range(A)]+[(a,i,m) for i in range(I+1)
            for m in range(q+i+1) if m!=1 for a in range(A) if not (a and m==0)]
        n=len(labels)
        check(len(G)==n and all(len(r)==n and all(type(x)==int for x in r) for r in G))
        np+=strict(G,('jet',q))
        print('  jet',q,'size',n,'PASS',flush=True)
        for row,(a,i,m) in zip(G,labels):
            for g,(b,k,h) in zip(row,labels):
                if i==k==-1:
                    mass[a][b]-=Q(2**q*g,fac(q)*N)
                    continue
                if min(i,k)==-1 or (i==k and m==h):
                    j=max(i,k);r=max(m,h);T=q+j
                    coeff=Q(g*fac(j)*2**r,N*3**T*fac(r)*fac(T-r))
                    p=mix(r,T-r,-2,1,j)*Q(2**(T-r),2**j)
                    B[r][a][b]-=coeff*(p if min(i,k)<0 else 1+(I+1)*(xi if I<=7 else 40*xi))
                if min(i,k)<0:continue
                for d in range(max(m,h),q+i+k+1):
                    l=q+i+k-d; t=1+d//2
                    z=g*fac(i)*fac(k)*4**(L-d-l)*fac(L-d)//fac(l)
                    left=vector(q,i,k,m,d)
                    right=vector(q,k,i,h,d)
                    for r,x in enumerate(left):
                        if not x:continue
                        hr=H[d][t*a+r];v=z*x
                        for s,y in enumerate(right):
                            hr[t*b+s]-=v*y
    nr=strict(mass,'mass')+strict([[B[0][0][0]]],'V0')
    for m in range(2,25):nr+=strict(B[m],('mode',m))
    print('  mass, modes, disk beyond L PASS',flush=True)
    nh=0
    for d,M in enumerate(H):
        t=1+d//2
        den=N*9**d*4**(L-d)*fac(L-d)
        M[0][0]+=disk[d]*4**d*fac(d)*den
        for r in range(A*t):
            j=r%t
            M[r][r]+=eps*4**(d+j)*fac(d-2*j)*fac(2*j)*den
        V=[{j+a*t:y for j,y in row.items()} for a in range(A) for row in kernel(d,a)]
        try:nh+=restrict(M,V)
        except ArithmeticError: raise ArithmeticError(('four-body',d)) from None
    print('  pivots (input, mass + modes, four-body)',np,nr,nh,'PASS',flush=True)
    return L
