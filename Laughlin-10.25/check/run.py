"""Run from an unpacked 10.25 archive with python3 -I -B -S check/run.py."""
from pathlib import Path
from decimal import Decimal, getcontext
from hashlib import sha256
import sys,subprocess
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import blocks,cross
from blocks import check,Q,fac,exp_lo,kap,xi
getcontext().prec=25
def show(k,v):
    print(k,Decimal(v.numerator)/Decimal(v.denominator),flush=True)
def verify_inputs():
    for f in ('single.json','joint.json','angle.json'):
        print(f,sha256((here/f).read_bytes()).hexdigest(),flush=True)
    for I in range(10):
        u=1/exp_lo(50-I)
        upper=Q(25*10**(2*I),fac(I))/exp_lo(50)*(1+u)/(1-u)**3
        check(upper<(1 if I<=7 else 40)*xi)
    cross.run(9,[2,3,4,5])
def estimates():
    # I_d^- and P_L use the same Taylor bound. 2*sqrt(3R/2) is
    # strictly less than 13, hence (5+sqrt(3R/2))^2 < 150.
    R=25
    check(3*R*2<13**2 and 23**2<4*150)
    for L,C,lower in [(21,920,Q('.682')),(16,670,Q('.939')),(18,730,Q('.866'))]:
        p=1-sum(Q(R)**k/fac(k) for k in range(L+2))/exp_lo(R)
        check(p>lower and kap**2*R**2/lower<C)
        check(Q(20*R,3)*(1+kap/(1-xi))/(2*lower)<250)
        show('P'+str(L)+' lower',p)
    # Recheck the infinite angular tail, from degree 25 onwards.
    e=Q('.000006')
    upper=exp_lo(16)+Q(16**121,fac(121))/(1-Q(16,122))
    v=1/exp_lo(Q(50,3))
    check(e/2*sum(Q(32)**i/fac(i) for i in range(26))>3*upper)
    check(e*kap<Q('.000007'))
    check(e*(1+upper*25*v*(1+v)/(1-v)**3)/(3*(1-xi))<Q('.00003'))
def main():
    # The base run includes the independent 10.24 front end and older tests.
    subprocess.run([sys.executable,'-I','-B','-S',str(here.parent/'base'/'recompute.py')],check=True)
    print('--- 10.25 ---',flush=True)
    verify_inputs();estimates()
    chi=Q('1.0036')
    su,sb,se=Q('.516'),Q('.9605'),Q('8e-7')
    ju,jb,je,jf=Q('.9681'),Q('.996'),Q('1.6e-6'),Q('1.3661')
    for name,I,qs in [('single',8,[2,3,4,5]),('joint',6,[2,3,4]),('angle',7,[2,3,4])]:
        cfg=blocks.json.loads((here/(name+'.json')).read_text())
        check(cfg['I']==I and sorted(map(int,cfg['jets']))==qs)
    check(blocks.inspect(here/'single.json',su,1-sb,se)==21)
    check(blocks.inspect(here/'joint.json',ju,1-jb,je,chi,jf)==16)
    def residue(u,b,eps,C):
        return 1-xi-u-Q('.000007')-eps*C,1-b-Q('.00003')-eps*250
    g=Q('.483'); gam=Q('.039'); sigma=Q('.0308')
    gs,ds=residue(su,sb,se,920)
    gj,dj=residue(ju,jb,je,670)
    fj=jf+335*je
    check(gs==Q('.483256999')>g and ds==Q('.03927')>gam)
    check(gj==Q('.030820999')>sigma and dj==Q('.00357')>0)
    a=Q('1.364494908857396')+Q('.0036654328125')
    check(fj==Q('1.366636')<a==Q('1.368160341669896'))
    for key,value in [('gs',gs),('ds',ds),('gj',gj),('dj',dj),('fj',fj)]:show(key,value)
    zeta=Q('.983161626795')
    check(zeta-Q('.979088178535')-Q('.00396455802993474584')>Q('.00010889'))
    rho=zeta/chi**2
    lam=Q('.0415')
    check(0<rho<1 and 0<lam<(1-rho)*g+rho*sigma<g)
    sharp=lam*(g+gam*lam)
    check(sharp==Q('.02011166775')>lam*g==Q('.0200445')>Q(1,50))
    check(g+476*Q(1,50)==Q('10.003')>10>9*kap)
    check(g+474*sharp==Q("10.0159305135")>10)
    for key,value in [('rho',rho),('relative term',(1-rho)*g),('extra term',rho*sigma),
                      ('total',(1-rho)*g+rho*sigma),('lambda',lam),('g lambda',g*lam),
                      ('with recollision',sharp)]:show(key,value)
    # A separate joint certificate. None of its coefficients are mixed
    # with the preceding joint certificate, only the single bound is shared.
    print('--- second joint test ---',flush=True)
    au=Q('.9981'); af=Q('1.3645'); alt=Q('1.03946')
    check(blocks.inspect(here/'angle.json',au,1-jb,je,alt,af)==18)
    ga,da=residue(au,jb,je,730)
    check(ga==Q('.000724999')>Q('.0007') and da==Q('.00357')>0)
    check(af+365*je==Q('1.365084')<a)
    rho2=zeta/alt**2
    check(Q('.91')*alt**2-zeta==Q('.000072526561')>0)
    check(rho2<Q('.91') and g**2*Q('.09')==Q('.02099601')>Q('.02'))
    l2=Q('.0441')
    check((1-rho2)*g+rho2*Q('.0007')>Q('.09')*g+Q('.91')*Q('.0007')==Q('.044107')>l2)
    d2=l2*(g+gam*l2)
    check(l2*g==Q('.0213003') and d2==Q('.02137614759'))
    check(g+446*d2==Q('10.01676182514')>10)
    for k,v in [('rho2',rho2),('angle term',1-rho2),('relative only',g**2*Q('.09')),
                ('second lambda',l2),('second bound',d2)]:show(k,v)
    print('PASS all 10.25 finite checks',flush=True)
if __name__=='__main__':main()
