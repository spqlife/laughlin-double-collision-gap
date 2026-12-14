"""Single-contact estimate on all compatible fields.
Rebuild the two squares in Jets directly in the coordinates of Joint.
All constants are exact. No optimizer or model-size input."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import W,pp,allowed,zero,restrict
from modes import Q,fac,comb,check,exp_lo

def row(s):
    a=list(map(Q,s.split()))
    x,y=a[-2:]
    return [[a[0],0,a[1]],[a[2],0,*a[3:5]],[a[5],0,*a[6:9]],
            [(-40*x+60*y)/7,0,(-30*x+37*y)/20,x,(10*x-5*y)/4,y]]

def single():
    alpha,b,c,xi=map(Q,('.737229','.139025','.002018','.000000001'))
    pars=[row('5.6 -1.28 14.25 -4.27 6 2.62 -.71 -6 -12 -3.746225 3.05876'),
          row('-3.18 1.01 -5.67 -2.37 0 32.37 -6.83 0 0 .08 .11')]
    # Mass. The test tail is bounded in verify.common().
    check(1-xi-alpha-(1+xi)*(b+c+Q('.000006'))>Q('.12'))
    for m in range(25):
        if m==1:continue
        price=3*Q(-1,2)**m+sum(z*Q(comb(j,m)*2**(j-m),3**j) for j,z in [(18,b),(37,c)] if j>=m)
        for i in range(4):
            T=i+2
            if m>T:continue
            v,w=[a[i][m] for a in pars]
            price-=alpha*Q(fac(i)*2**m,8*3**T*fac(m)*fac(T-m))*(
                       (1+4*xi)*(v*v+w*w)+4*pp(2,i,m)*v)
        check(price>0)
    n=0
    for d in range(0,38):
        disc=1-sum(Q(25)**i/fac(i) for i in range(d+1))/exp_lo(25)
        rho=Q('.49') if d<=6 else Q('.03') if d<=8 else 0
        spent=alpha*rho+(b*Q(comb(18,d),2**18)+c*Q(comb(37,d),2**37))/(2*(1-xi))
        check((1-Q('.63')-Q('.00003'))*disc>spent)
        if d>8:continue
        dim=d//2+1
        A=zero(dim)
        A[0][0]=rho*4**d*fac(d)
        for i in range(4):
            for k in range(4):
                l=2+i+k-d
                if l<0:continue
                for a in pars:
                    def form(i,k):
                        return [sum(x*y for x,y in zip(a[i],col)) for col in
                                zip(*(W(2,i,k,m,d) for m in range(i+3)))]
                    u,v=form(i,k),form(k,i)
                    for j,x in enumerate(u):
                        for t,y in enumerate(v):
                            A[j][t]-=x*y*Q(fac(i)*fac(k),8*4**l*fac(l))
        V=allowed(d,0)
        # Degree 8 has an exact kernel. Change basis so all but one
        # row and column vanish, then check the remaining entry.
        if d==8:
            check(len(V)==4)
            V=[{0:5,1:-2},{1:-8,2:5},{1:16,3:5},{1:256,4:5}]
            check(all(sum((8-3*j)*4**j*x for j,x in u.items())==0 for u in V))
            check(all(sum(A[j][k]*x*y for j,x in u.items() for k,y in v.items())==0
                      for u in V[1:] for v in V))
            V=V[:1]
        n+=restrict(A,V)
    print('PASS   compatible single contact  .12 mass + .63 double, pivots',n,flush=True)

if __name__=='__main__':single()
