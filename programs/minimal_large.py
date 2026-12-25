# Theorem 6 for D >= 40: the constants of the hand proof, repeated in ball arithmetic. The centres c are those of the paper.
# Instead of the hand bounds for S, B and M the suprema are taken over a covering of the t axis by boxes; to the right of the last box the functions decrease.
# v is replaced by its bound exp(pi^2/(6 D^2))-1, which decreases in D, so one evaluation at D0 covers every D >= D0 of the same parity.
# Control: for D0 = 10 the inequality must fail.
import sys
from flint import arb,acb,ctx
ctx.prec=120
r=arb(3)/10; c0=(arb.pi()/2).sqrt()
vb=lambda D:(arb.pi()**2/(6*D*D)).exp()-1
ve=lambda D:(1+arb(2)/D).gamma()/(1+arb(1)/D).gamma()**2-1
def sup(F,b,N):
    m=arb(0)
    for j in range(N):
        t=arb(b*(j+0.5)/N,b/N/2*1.0000001); x=F(t).upper(); assert x.is_finite(); m=x if x>m else m
    return m
rt=lambda x: x.abs_upper().sqrt()   # upper bound for the square root on a box; all terms below increase with it
def odd():
    z=acb(arb('2.088843'),arb('7.461489')); a=z.real; R=abs(z); A=a-r; Q=R+r
    S=sup(lambda t:abs(1-z*t)*(-a*t).exp(),12,6000)
    B=sup(lambda t:R*(-a*t).exp()*abs(2-4*z*t+(z*t)**2),16,6000)
    M=sup(lambda t:t*t*(1+Q*t)*(-A*t).exp(),20,6000)
    return z,abs(1-(1+z)*(-z).exp()),abs(z*(-z).exp()),S,B,M
def even():
    z=acb(arb('2.811'),arb('7.928')); a=z.real; R=abs(z); A=a-r; Q=R+r
    S=sup(lambda t:(1+c0*rt(R*t)*(1+R*t))/2*(-a*t).exp(),12,6000)
    def b(t):
        x=R*t; q=rt(x); return R/2*(-a*t).exp()*((2+x*x)*(1+c0*q)+5*c0*x*q)
    B=sup(b,16,6000)
    M=sup(lambda t:t*t*(1+c0*rt(Q*t)*(1+Q*t))/2*(-A*t).exp(),20,6000)
    return z,abs(1-z*z/2*z.bessel_k(acb(2))),abs(z*z/2*z.bessel_k(acb(1))),S,B,M
def test(name,d,D0):
    z,p,q,S,B,M=d; v=vb(D0); assert ve(D0)<=v
    H=p+abs(z)**2*S*v/2; dH=q-B*v/2; need=dH*r-M*r*r/2; ok=bool(H<need) and bool(z.real>r)
    print("%s D0=%d |phi(c)| %s |phi'(c)| %s S %s B %s M %s : |H(c)| <= %s, |H'(c)|r-Mr^2/2 >= %s"%((name,D0)+tuple(x.str(5,radius=False) for x in (p,q,S,B,M,H,need))),ok); return ok
o,e=odd(),even()
main=test('odd ',o,41) and test('even',e,40)
more=test('odd ',o,23) and test('even',e,30)
ctrl=test('odd ',o,11) or test('even',e,10)
ok=main and more and not ctrl
print('RESULT minimal_large constants hold for D>=40, also for even D>=30 and odd D>=23 ; control D=10,11 fails as it must' if ok else 'RESULT minimal_large FAILED')
sys.exit(0 if ok else 1)
