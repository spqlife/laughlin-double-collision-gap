"""Independently expand the polynomials in the original three variables."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from blocks import *
import audit
def run(I,qs):
    n=0;c=0
    # In audit.raw the Z variable of a homogeneous form is set to one.
    # Its exponent follows from total degree. X,Y are transformed last.
    for q in qs:
        for i in range(I+1):
            T=q+i
            for m in range(T+1):
                p=mix(m,T-m,-2,1,i)*Q(2**(T-m),2**i)
                check(audit.prod(((-1,1,m),(1,2,T-m)))[q]==p)
                c+=1
            asc=[[audit.prod(((1,1,a),(1,-2,T-a)))[m] for a in range(T+1)] for m in range(T+1)]
            for k in range(I+1):
                for d in range(T+k+1):
                    for j in range(1+d//2):
                        raw=audit.raw(T+k-d,d-2*j,2*j)
                        w=[raw.get((a,T-a),0) for a in range(T+1)]
                        for m in range(T+1):
                            v=sum(e*b for e,b in zip(asc[m],w))
                            check(v*3**d==vector(q,i,k,m,d)[j]*3**T)
                            n+=1
    print('PASS independent polynomial expansions',c,n,flush=True)
if __name__=='__main__':run(9,[2,3,4,5])
