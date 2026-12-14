"""Arithmetic for the analytic manuscript. No external packages, no Lean files.
Run with python3 -I -B -S check/recompute.py from the source directory.
The imported routines are the 10.23 finite certificate checks. They have no
dependency on a solver. Floats and decimal formatting are for display only.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal, getcontext
from math import comb
import sys, json, hashlib
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import modes, check, single, front, audit, verify
ok = modes.check
getcontext().prec = 26

def show(key,x):
    print(key,Decimal(x.numerator)/Decimal(x.denominator),flush=True)
def q(s):
    return F(str(s))
def gauss(t):
    # The three outputs are the linear coefficient, constant and decay rate.
    v=1/t-1
    w=v+F(1,9)
    c=F(16,9)/(t*w)
    return (c*(v/w)**2,c/(6*w),F(2,3)*v/w)
def expneg(x):
    return 1/modes.exp_lo(x)
# Verify the coordinate changes as quadratic identities on rational probes.
# (p,q) = (sqrt(2/3) P, sqrt(3)/2 Q) with P=x-z, Q=a-w.
def probes(dim):
    for i in range(dim):
        for j in range(i,dim):
            yield tuple(F(int(k==i or k==j)) for k in range(dim))
for x,z,w0 in probes(3):
    ctr=(2*x+z)/3
    P=x-z; Q=ctr-w0
    P1=x-w0; Q1=(2*x+w0)/3-z
    ok(2*x*x+z*z==3*ctr**2+F(2,3)*P**2)
    ok(P1==P/3+Q and Q1==F(8,9)*P-Q/3)
    ok(F(2,3)*P1**2+F(3,4)*Q1**2==F(2,3)*P**2+F(3,4)*Q**2)
    T=z-w0; U=3*x-2*z-w0
    ok(ctr-z==F(2,9)*(U-T) and 3*ctr+z-4*w0==F(2,3)*(U+5*T))
    ok(2*x*x+2*z*z+w0*w0==5*((2*x+2*z+w0)/5)**2+F(2,3)*T*T+F(2,15)*U*U)
    ok(3*x*x+z*z+w0*w0==5*((3*x+z+w0)/5)**2+F(3,4)*(x-z)**2+(3*x+z-4*w0)**2/20)
    ok(2*x*x+z*z+w0*w0==4*((2*x+z+w0)/4)**2+(2*x-z-w0)**2/4+(z-w0)**2/2)
ok(F(3,2)*F(4,3)*F(2,3)==F(4,3))
ok(F(3,2)*F(5,6)==F(5,4))
print('PASS coordinate identities and normalizations')
xi=F(1,10**9)
kap=1+xi
b=1+F(21,10**8)
a=F('1.364494908857396')
sig=F('.000393')
g=F('.1217')
theta=F(3,160)
cfgpath=here/'complete.json'
ok(hashlib.sha256(cfgpath.read_bytes()).hexdigest()=='e1a2d05f16f16d119d07a0a6672af1a94850bcf85cc942e9c5bd588bd2d5c3e2')
cfg=json.loads(cfgpath.read_text())
den=cfg['scale']
ok(den==10**15 and cfg['scalar']==den*a and cfg['J']==10 and cfg['I']==5)
ok(cfg['R']==1 and F(cfg['eta'])==0 and F(cfg['slack'])==q('.000006'))
ok(set(cfg['jets'])=={'2','3'} and len(cfg['occ'])==15)
ok(len(cfg['aux'])==221 and len(cfg['pair'])==120 and len(cfg['cost'])==19)
ok(max(map(abs,cfg['cost']))<10*den and cfg['cost'][:2]==[0,0])
ok(len({(r,j) for r,j,_ in cfg['aux']})==len(cfg['aux']))
ok(2*verify.lattice(25)<xi)
ok(1- F(44,49)**2/2+F(44,49)**4/24-F(44,49)**6/720>q('.62'))
ok(max(x*x+y*y-F(124,100)*x*y for x in (10,11) for y in (10,11))<100)
ok(gauss(F(1,2))==(F(324,125),F(12,25),F(3,5)))
ok(gauss(F(3,4))==(3,2,F(1,2)))
slope,const,dec=gauss(F(1,2))
ok(slope/dec**2+const/dec==8 and slope/(4*dec)==F(27,25))
ok(3*100+2*10==320)
# For j >= 2 a common majorant is 43500 j^4 exp(-15 j^2).
ok(15*25*(8+108)==43500)
far=43500*16*expneg(60)/(1-F(3,2)**4*expneg(75))
ok(kap**2*far<F(1,10**12))
for x,v in [(15,'3.06e-7'),(F(363,20),'1.32e-8'),(F(50,3),'5.78e-8'),(F(121,6),'1.75e-9')]:
    ok(expneg(x)<q(v))
E0=6*(1+F(100,6))*q('5.78e-8')+25*(1+F(121,6))*q('1.75e-9')+F(1,10**12)
ok(E0<q('.0000071') and 4*kap*E0<q('.00004'))
ok(15*(8+F(27,25)*121)<2081)
image=kap**2*(6*1740*q('3.06e-7')+25*2081*q('1.32e-8'))+F(1,10**12)
high=3200*kap**2*F(2,3)**48
ok(image<q('.003882') and high<q('.00001130'))
ok(image+high<q('.0038926619744')<q('.0039'))
for k,v in [('moment 0',E0),('moment 1',4*kap*E0),('image',image),('high',high),('sum',image+high)]:show(k,v)
# Exact low and high mode bounds. Only j=4r is needed for the high rows.
def X(r):return kap*F(4**(4*r),comb(4*r,r)*3**(3*r))
def demand(r):return F(4,3**(r+2))*(4*a*(r+1)+(8*r-1)*(-1)**r)
def supply(w,r):return sum(w[j]*F(comb(j,r)*3**r,4**j) for j in range(r,11))
def aux(r):return kap*sum(F(v,den) for i,j,v in cfg['aux'] if i==r)
v=[F(z,den) for z in cfg['w']]
ok(v[0]==F('.949193266107529') and b*b*v[0]<q('.949193665'))
for r in (1,*range(3,11)):
    ok(supply(v,r)>0 and supply(v,r)>=demand(r)+aux(r))
auxex=sum(aux(r)*X(r) for r in range(11,15))
show('derivative remainder',auxex)
ok(auxex<=q('.000151386'))
ok(all(demand(r)<0 for r in (11,13,15)))
ok(X(12)<q('7.58') and X(14)<q('8.18'))
ok(demand(12)*q('7.58')+demand(14)*q('8.18')<q('.00121'))
ok(demand(16)<q('.000006')*q('.95')**16)
ok(q('.00121')+q('.00012')*kap<q('.001331'))
ok(q('.000006')*400*kap**2<q('.002400001'))
base=q('.949193665')+q('.002400001')+q('.000151386')
ok(base+q('.001413546')<=q('.9531585981'))
ok(base+q('.001331')==q('.953076052'))
ok(q('.9998')-q('.02806956')-q('.017207347')-a/1000<=q('.9531585981'))
# Enumerate all prefix-allowed words, using integer weights.
wi=[0,12997,9082,6926,3011,1875,740,443,147,110,74]
w=[F(z,10**6) for z in wi]
L=[()]; count=[]; peaks=[]
for s in range(1,11):
    L=[u+(j,) for u in L for j in range(u[-1] if u else 1,11) if sum(u)+j>=s*s+s-1]
    count.append(len(L))
    peaks.append(max((sum(wi[j] for j in u) for u in L),default=0))
ok(count==[10,51,176,449,838,952,519,96,2,0] and sum(count)==3093)
ok(peaks==[12997,16008,16748,16895,16969,16970,16378,13515,702,0])
print('counts',count,'peaks',peaks)
A=q('.0110415562'); B=q('.0024035625')
def mixcost(r):return F(4,3**(r+2))*(A*(1-8*r)*(-1)**r+4*B*(r+1))
for r in (1,*range(3,11)):ok(supply(w,r)>=mixcost(r))
ok(mixcost(11)<q('.000033')*F(comb(21,10),2**22))
mix=q('.016970')*b+q('.000033')*kap
ok(mix==q('.017003003563733'))
# Projection constants, with separate and combined error bounds.
scale=F(61,40);tau=F(5,2)
z=1-scale*A; eta=scale*B
ok(z==q('.983161626795') and eta==q('.0036654328125'))
ok(q('.9531585981')+scale*mix<q('.979088178535'))
allow=z-q('.979088178535')
ok(allow==q('.00407344826'))
ok(z-q('.953076052')-scale*mix>q('.00414')>q('.00407'))
cost=z*q('.00001')+(a+eta)*q('.00004')+q('.0039')
ok(allow-cost==q('.00010889023006525416'))
ok(sig==q('.0026')-q('.0022')-q('.000007'))
ok(q('.0009')-q('.00083')-q('.00003')==q('.00004'))
ok(q('.0012')+sig*tau**2<eta and z<(1-theta)*(1+2*sig*tau))
absbound=q('.99999')-q('.9531585981')-a*q('.00004')-q('.0039')-q('.0012')*(4*kap+q('.00004'))
ok(absbound>q('.038') and F(2,3)*absbound>F(1,40))
show('coarse allowance',allow);show('refined allowance',z-q('.953076052')-scale*mix)
show('combined spend',cost);show('slack',allow-cost);show('absolute projection',absbound)
ok(1-xi-q('.737229')-kap*(q('.139025')+q('.002018')+q('.000006'))==q('.121721998858951')>g)
delta=q('.12')**2*theta; lam=g*theta
sharp=lam*(g+q('.63')*lam)
ok(delta==q('.00027') and sharp==q('.00028098456821484375'))
ok(q('.12')+36600*delta==q('10.002')>10)
ok(g+35200*sharp==q('10.0123568011625')>10)
show('standard bound',delta);show('strengthened bound',sharp)
print('PASS manuscript arithmetic',flush=True)
# Original finite matrix checks. The old verify.common() also checks the
# historical Weyl bounds, which are independent of the new Gaussian bounds.
verify.common()
single.single()
check.testjoint(cfg)
front.main(cfg)
audit.jet();audit.dimensions();audit.front()
print('PASS finite matrices and coefficient checks',flush=True)
