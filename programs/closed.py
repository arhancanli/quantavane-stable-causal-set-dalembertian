# Lemma 4: comparison of the closed form a E[phi(sqrt(Z) tau)] with the definition (g = a+T[K], formula (TK) of Section 5), D = 2..9, numerical in ball arithmetic.
# The coefficients b_n come from p(v) = b_0 prod_{j=1}^n (1-D v/(2j)), n = floor(D/2)+1, by exact rational arithmetic.
# Control: with b_1 changed by one part in a thousand the comparison must fail for every D.
import sys
from fractions import Fraction as Fr
from math import comb,factorial
from flint import arb,acb,ctx,fmpq
ctx.prec=100   # the part 0 < s < 1e-6 of the integrals is left out; it is of order 1e-10 relative to |a|
q=lambda x: arb(fmpq(x.numerator,x.denominator))
I=lambda F,a,b: acb.integral(F,acb(a),acb(b),rel_tol=arb(2)**-50,abs_tol=arb(2)**-60)
def beta(D):
    n=D//2+1
    def p(v):
        r=Fr(1)
        for j in range(1,n+1): r*=1-Fr(D)*v/(2*j)
        return r
    return [sum((-1)**m*comb(k,m)*p(Fr(-m)) for m in range(k+1)) for k in range(n+1)]
assert beta(3)==[1,Fr(-27,8),Fr(9,4)] and beta(4)==[1,-9,16,-8]
def compare(D,z,bump):
    n=D//2+1; nu=arb(D)/2-1; pi=arb.pi(); mu=n-nu; C=2*pi**(arb(D-1)/2)/(arb(D+1)/2).gamma()/D/2**D
    Et2=C**(-arb(2)/D)*(1+arb(2)/D).gamma(); a=-(2 if D%2 else 4)/Et2
    b0=-a*2**n*factorial(n)*C*D/(2*(2*pi)**nu*arb(2)**(mu-1)*mu.gamma())
    b=[q(x) for x in beta(D)]; b[1]=b[1]*(1+bump)
    top=(arb(60)/C)**(arb(1)/D); top=float(top.mid()); lo=1e-6
    def F(s,_):   # a box on which K_nu is not analytic contains s = 0, where the value is not finite, and the integrator divides it
        V=C*s**D; P=acb(0)
        for k in range(n,-1,-1): P=P*V+b[k]/factorial(k)
        x=z*s; return s**(D-1)*P*(-V).exp()*(-nu*x.log()).exp()*x.bessel_k(acb(nu))
    left=a+2*(2*pi)**nu*b0*I(F,lo,top)
    ph=(lambda x:1-(1+x)*(-x).exp()) if D%2 else (lambda x:1-x*x/2*x.bessel_k(acb(2)))
    right=a*I(lambda s,_: C*D*s**(D-1)*(-C*s**D).exp()*ph(z*s),lo,top)
    return float(abs(left-right).upper())/float(abs(a).lower())
ok=True
for D in range(2,10):
    d=[compare(D,z,0) for z in (acb(1),acb(2.5),acb(1,2),acb(0.3,3))]; c=compare(D,acb(0.3,3),arb('0.001'))
    good=max(d)<2e-6 and c>1e-5; ok=ok and good
    print('D=%d'%D,'b/b0 =',[str(x) for x in beta(D)],'largest difference/|a| %.1e'%max(d),'control %.1e'%c,good)
print('RESULT closed form and definition agree, D=2..9 ; control fails as it must' if ok else 'RESULT closed FAILED')
sys.exit(0 if ok else 1)
