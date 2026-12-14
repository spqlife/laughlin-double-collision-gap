"""Run with python3 -I -S -B joint/verify.py. No floats in any decision."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
import front
from single import single
from check import testjoint
from modes import Q,fac,check,exp_lo
def lattice(t):
    z=1/exp_lo(t)
    return 25*z*(1+z)/(1-z)**3
def common():
    xi=Q(1,10**9); k=1+xi
    # Low-mode commutators and tail of the test field.
    check(Q(25*10**10,fac(5))/exp_lo(50)*(1+1/exp_lo(45))/(1-1/exp_lo(45))**3<xi)
    gamma=Q(6,10**6)
    up16=exp_lo(16)+Q(16**121,fac(121))/(1-Q(16,122))
    check(gamma/2*sum(Q(32)**i/fac(i) for i in range(26))>=3*up16)
    check(gamma*(1+up16*lattice(Q(50,3)))/(3*(1-xi))<Q('.00003'))
    # Fourth-order truncation error. The Gaussian with rate .1 is unfolded.
    rate=Q(1,10); eps=Q('.0000015')
    w=(1+2*rate)**14*(1+rate)/2*eps
    check(w*2*k*k/rate**2 < Q('.0022') and k*gamma < Q('.000007'))
    check(w*(1+lattice(25*rate))*(1+k/(1-xi))/rate<Q('.00083'))
    check(w*2*k*k/rate**2 + k*gamma<Q('.0026'))
    check(w*k*k/rate**2<Q('.00125'))
    check(w*(1+lattice(25*rate))*(1+k/(1-xi))/rate + Q('.00003')<Q('.0009'))
    check(4*k+Q('.001')<Q('4.002'))
    # Front end Gram for J<=10.
    e=Q('0.00000021')
    z=1/exp_lo(40)
    check(Q(25*10**20,fac(10))/exp_lo(50)*(1+z)/(1-z)**3/Q('.68')<e)
    gram=(1+e)**9*(1+18*((1-e)**(-8)-1)+720*((1-e)**(-7)-1))-1
    check(gram<Q('.0012'))
    u=Q(44,49)
    check(1-u*u/2+u**4/24-u**6/720>Q('.62') and 2*121*Q('.38')<100)
    sig=Q('.56'); lam=60*(1-sig)/(1+sig)
    z=1/exp_lo(lam)
    check(6*z+25/exp_lo(lam*Q('1.21'))+25*z*((1+z)/(1-z)**3-1)<Q('0.00000031'))
    def dominates(a,c,s):
        x=3*a-(5/s+Q(1,2))/6
        y=c-(1/s+Q(5,2))/6
        check(x>0 and y>0 and x*y>=5*(1/s-Q(1,2))**2/36)
    dominates(Q('.85'),Q('.95'),sig)
    r=Q('.621'); t=Q('.96')
    dominates(r,r,Q(1))
    check(r/t*Q(49,48)<1)
    check(exp_lo(1)+Q(122,121*fac(121))<Q('2.719'))
    print('Gaussian bounds, lattice sums and Gram allowance PASS',flush=True)
def finish(cfg,stats):
    p,a,B,J=stats
    k=Q('1.000000001')
    check(1<=a<=Q('1.8'))
    per=Q('0.00000031')*B*Q(20,9)*Q('2.55')*k*k/Q('.15')**2/Q('.05')
    high=Q(20,9)*B*3*Q('.621')*48*Q(621,960)**47*k*k/Q('.04')**2
    slack=Q(cfg.get('slack','0.000002'))*k*k/Q('.05')**2
    check(slack>0)
    # Sum single-mode tail directly to 30, then geometric at ratio .41.
    def one(r,absval=False):
        b=4*a*(r+1)+(8*r-1)*(1 if absval else (-1)**r)
        return max(0,b)*Q(4,3**(r+2))*fac(r)*Q(2719,1000*r)**r*k
    check(Q(32,31)**2/3<Q('.41'))
    tail=sum(one(r) for r in range(J+1,31))+one(31,True)/Q('.59')
    total=p+Q('.0002')+a*Q('.001')+Q('.0012')*Q('4.002')+Q('.0012')+per+high+slack+tail
    print('B %.7f period %.8f high %.8f slack %.8f tail %.8f margin %.9f'%(B,per,high,slack,tail,1-total),flush=True)
    check(1-total>=Q(cfg['delta']))
    print('PASS  delta',cfg['delta'],'eta',cfg.get('eta',0),'order',cfg['R'],flush=True)
if __name__=='__main__':
    common()
    single()
    for f in (list(map(Path,sys.argv[1:])) or sorted(Path(__file__).parent.glob('*.json'))):
        cfg=json.loads(f.read_text());print(f.name,flush=True)
        testjoint(cfg);finish(cfg,front.main(cfg))
