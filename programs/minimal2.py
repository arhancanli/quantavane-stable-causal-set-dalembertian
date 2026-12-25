# Theorem 5 (check) and Theorem 6 for D = 4..40, program 2: rigorous numerical integration in ball arithmetic, no power series of the symbol.
# D = 3: h(w) = 1-(24/w) int t f(t^3) e^(-wt) dt with the kernel f = e^(-x)(1-27x/8+9x^2/8), that is, from the definition (2) and not from Lemma 4; w = iy.
#        Net on 1 <= y <= 6 with |d/dy (h/w^2)| <= 1/3; y <= 1 by the same bound; y >= 6 is step (b) of the proof in the paper.
# D = 4 (control, two zeros): from the definition, with K_1 and (1,-9,16,-8); the change of the argument is taken on a fine net, not certified between its points.
# D = 4..40: h = int_0^oo D t^(D-1) e^(-t^D) phi(wt) dt and h' at the centres in the table below, then Rouche's theorem in |w-c| < 1/1000.
#        Control: D = 3 with the centre of D = 5 must not give a certificate.
# K_1 and K_2 have a cut on the negative axis. The integrands do not use the flag of acb.integral that asks whether they are analytic on a box. This does no harm here:
# Im w >= Re w for all centres, so a box around t that meets the cut also contains t = 0, where the value is not finite, and the integrator divides the box.
import sys
from flint import arb,acb,ctx
ctx.prec=90
def I(F,a,b): return acb.integral(F,acb(a),acb(b),rel_tol=arb(2)**-60,abs_tol=arb(2)**-70)
def f3(x): return (-x).exp()*(1-27*x/8+9*x*x/8)
def h3(w): return 1-24/w*(I(lambda t,_: t*f3(t**3)*(-w*t).exp(),0,4)+acb(arb(0,1e-20),arb(0,1e-20)))   # tail beyond 4: < 1e-23
E0=(arb(2)/3).gamma()/3
assert E0>arb(1)/3
y=1.0; e=-h3(acb(0,1)); tot=e.arg(); assert abs(e-E0)<arb(1)/3+arb(1e-10); n=0; prev=e; mn=9
while y<6.0:
    st=min(float(abs(prev).lower())*2.0,6.0-y); st=max(int(st*2**20),1)/2**20
    y2=min(y+st,6.0); e=-h3(acb(0,y2))/(arb(y2)**2); assert arb(y2-y)/3<abs(prev); tot+=(e/prev).arg(); prev=e; y=y2; n+=1; mn=min(mn,float(abs(e).lower())*max(1,1)*y*y/min(1,y*y*0.4513))
ok3=(prev.real<0) and (tot<-arb.pi()/2) and (tot>-3*arb.pi()/2)
print('D=3: net points',n,'arg E(6i) =',tot.str(6),'(must be in (-3pi/2,-pi/2)); smallest |h|/min(1,y^2E0) on net %.4f'%mn)
print('D=3 zero-free by program 2:',bool(ok3))
def h4(z): # original definition in units rho=1, z=sqrt Z
    C=arb.pi()/24
    def F(s,_):
        V=C*s**4; return s*s*(1-9*V+8*V*V-4*V**3/3)*(-V).exp()*(z*s).bessel_k(acb(1))
    return 1-4*arb.pi()/z*I(F,0.0005,6.0)
C4=(arb.pi()/24)**(arb(1)/4)
tot4=arb(0); p=None
for j in range(0,281):
    y=0.6+j*0.05-0.0; v=-h4(acb(0,arb(y)*C4))/(arb(y)**2)
    if p is None: tot4=v.arg()
    else: tot4+=(v/p).arg()
    p=v
nz=-(tot4-(-p).arg())/arb.pi()-1
print('control D=4 (original definition): zeros in Re w>0 =',nz.str(5))
TAB=[(4,0.62444,8.39942),(5,0.77178,7.97187),(6,1.77022,8.58165),(7,1.39753,7.98987),(8,2.23778,8.51080),(9,1.68013,7.92611),
     (10,2.46447,8.42499),(11,1.82774,7.86250),(12,2.58847,8.35324),(13,1.91305,7.80976),(14,2.66234,8.29634),(15,1.96610,7.76733),
     (16,2.70918,8.25124),(17,2.00094,7.73313),(18,2.74033,8.21507),(19,2.02480,7.70525),(20,2.76182,8.18563),(21,2.04171,7.68222),
     (22,2.77709,8.16131),(23,2.05402,7.66296),(24,2.78821,8.14095),(25,2.06319,7.64664),(26,2.79645,8.12369),(27,2.07014,7.63267),
     (28,2.80267,8.10890),(29,2.07550,7.62059),(30,2.80742,8.09610),(31,2.07968,7.61005),(32,2.81109,8.08492),(33,2.08298,7.60078),
     (34,2.81395,8.07509),(35,2.08561,7.59258),(36,2.81619,8.06637),(37,2.08772,7.58526),(38,2.81795,8.05860),(39,2.08943,7.57870),
     (40,2.81935,8.05163)]
good=[]; ctrl=False
for D,a,b in [(3,0.77178,7.97187)]+TAB:
    w=acb(a,b); odd=D%2; B=float(80)**(1.0/D); t0=0.0 if odd else 1e-3
    ph=(lambda x: 1-(1+x)*(-x).exp()) if odd else (lambda x: 1-x*x/2*x.bessel_k(acb(2)))
    dp=(lambda x: x*(-x).exp()) if odd else (lambda x: x*x/2*x.bessel_k(acb(1)))
    err=acb(arb(0,1e-11),arb(0,1e-11))   # [0,t0]: |Phi|<=2, mass t0^D<=1e-12; tail beyond t^D=80 far below
    h=I(lambda t,_: D*t**(D-1)*(-t**D).exp()*ph(w*t),t0,B)+err
    d=I(lambda t,_: D*t**D*(-t**D).exp()*dp(w*t),t0,B)+err
    r=arb(1)/1000; R=abs(w)+r; M=(1+R) if odd else (1+(arb.pi()/2).sqrt()*(R.sqrt()+R*R.sqrt()))/2
    if abs(h)+M*r*r/2<abs(d)*r and w.real>r:
        if D==3: ctrl=True
        else: good.append(D)
ok=bool(ok3) and bool(abs(nz-2)<0.01) and not ctrl and good==list(range(4,41))
print('RESULT minimal2 D=3 zeros=0 ; unstable for every D=4..40 ; controls D=4 zeros=2, D=3 without certificate' if ok else 'RESULT minimal2 FAILED')
sys.exit(0 if ok else 1)
