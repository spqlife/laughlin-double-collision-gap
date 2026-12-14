"""Independent, exact arithmetic for RelativeWords, RelativeRows and RelativeInsert."""
from fractions import Fraction as Q
from math import comb

w = [0,12997,9082,6926,3011,1875,740,443,147,110,74]
layer = [()]
counts, peaks = [], []
for s in range(1,11):
    layer = [v+(i,) for v in layer for i in range(v[-1] if v else 1,11)
             if sum(v)+i >= s*s+s-1]
    counts.append(len(layer))
    peaks.append(max((sum(w[i] for i in v) for v in layer),default=0))
    print(f'length {s:2d}   words {counts[-1]:4d}   maximum {peaks[-1]:5d}')
assert counts == [10,51,176,449,838,952,519,96,2,0]
assert sum(counts)==3093 and max(peaks)==16970
sigma,tau,theta = Q('.000393'),Q(7,4),Q('.0124')
zeta=(1-theta)*(1+2*sigma*tau)
eta=Q('.0012')+sigma*tau**2
assert (zeta,eta)==(Q('.9889584438'),Q('.0024035625'))
def charge(r):
    return (1-zeta)*Q(4*(1-8*r)*(-1)**r,3**(r+2))+eta*Q(16*(r+1),3**(r+2))
for r in [1,*range(3,11)]:
    credit=sum(Q(w[i]*comb(i,r)*3**r,10**6*4**i) for i in range(11))
    assert credit>=charge(r)
    print(f'r {r:2d}   coefficient slack {credit-charge(r)}')
assert charge(11) <= Q('.000033')*Q(comb(21,10),2**22)
assert Q('.0026')-Q('.0022')-Q('.000007')==sigma
a=Q('1.364494908857396')
delta=Q('.9998')-sum(map(Q,['.949193665','.015612848','.001594499','.002400001',
                            '.000151386','.001413546']))-a/1000
assert delta>=Q('.02806956')
slack=Q('.02806956')-(1-zeta)*Q('.9998')-eta/1000-Q('.016970')*Q('1.00000021')-Q('.000033')*Q('1.000000001')
assert slack==Q('.000024804985007')
gap=Q('.12')**2*theta
assert gap==Q('.00017856') and gap/Q('.00000225')==Q('79.36')
print('PASS 3093 words, 9 low modes, tail base, test-field reserve')
print('slack',slack,'gap',gap,'ratio',gap/Q('.00000225'))
