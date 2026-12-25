# Theorem 5 (check) and Theorem 6 for D = 4..40, program 1: ball arithmetic with power series.
# Symbol of the minimal operator (Lemma 4): h_D(w) = g(Z)/a = E[phi(w T)], w = C_D^(-1/D) sqrt(Z), T = xi^(1/D), xi exponential with mean 1.
# odd D:  h = w^2 J, J = (1/D) sum Gamma((n+2)/D)(-w)^n/n!
# even D: h = q G1 - sum_k q^(k+2) G_(k+2)/(k!(k+2)!) [psi(k+1)+psi(k+3)-2 ln(w/2)-(2/D)psi(1+2(k+2)/D)], q = w^2/4, G_m = Gamma(1+2m/D)
# Part 1: number of zeros with Re w > 0 for D = 3, and as controls for D = 4 and D = 5, where there are two.
# Part 2: a zero with Re w > 0 for each D = 4..40 by Rouche's theorem; control: the same search for D = 3 must not give a certificate.
# The program ends with exit code 1 if anything is open.
import sys
from flint import arb, acb, ctx
ctx.prec=220
DMAX=int(sys.argv[1]) if len(sys.argv)>1 else 40
NT=320
class Odd:
    def __init__(s,D):
        s.D=D; s.c=[]; f=arb(1)
        for n in range(NT):
            if n: f=f*n
            s.c.append((arb(n+2)/D).gamma()/D/f*(-1)**n)
    def E(s,w,der=0):
        # Horner with tail: ratio of terms <= ((n+2)/D)^{1/D} |w|/(n+1-der) <= 1/2 for n>=NT-1
        R=w.abs_upper(); n=NT-1
        assert (arb(n+3)/s.D)**(arb(1)/s.D)*R/(n-der)<arb(1)/2 and R<30
        r=acb(0)
        for k in range(NT-1,der-1,-1):
            f=1
            for j in range(der): f*=(k-j)
            r=r*w+s.c[k]*f
        f=1
        for j in range(der): f*=(n-j)
        last=abs(s.c[n])*f*R**(n-der)
        e=(last*2).upper(); return r+acb(arb(0,e),arb(0,e))
    def h(s,w): return w*w*s.E(w)
    def dh(s,w): return 2*w*s.E(w)+w*w*s.E(w,1)
class Even:
    def __init__(s,D):
        s.D=D; s.K=110; s.G1=(1+arb(2)/D).gamma(); s.a=[]; s.b=[]; f1=arb(1); f2=arb(2)
        for k in range(s.K):
            if k: f1*=k; f2*=(k+2)
            G=(1+arb(2*k+4)/D).gamma()/(f1*f2)
            s.a.append(G); s.b.append(arb(k+1).digamma()+arb(k+3).digamma()-2*(1+arb(2*k+4)/D).digamma()/D)
    def tail(s,w):
        R=w.abs_upper()/2; k=s.K-1; assert R<15 and R>0.001
        # rest of the series: |term| <= G q^{k+2}/(k!(k+2)!)*(4 ln(k+3)+2|ln(w/2)|+4+...), ratio < 1/2
        return (s.a[k]*R**(2*k+4)*(arb(100)+4*k)*4*k).upper()
    def both(s,w):
        q=w*w/4; L=2*(w/2).log(); h=acb(0); d=acb(0); p=acb(0)
        for k in range(s.K-1,-1,-1):
            t=s.a[k]*(s.b[k]-L); h=h*q+t; d=d*q+((2*k+4)*t-2*s.a[k])
        e=s.tail(w); e=acb(arb(0,e),arb(0,e))
        return q*s.G1-q*q*h+e, (2*q*s.G1-q*q*d+e)/w
    def h(s,w): return s.both(w)[0]
    def dh(s,w): return s.both(w)[1]
def mk(D): return Odd(D) if D%2 else Even(D)
def box(a,b): return arb((a+b)/2,(b-a)/2*1.0000001)
def cb(e): return acb(arb(0,e.upper()),arb(0,e.upper()))
def fbox(m,D,a,b):
    # enclosure of e(y) on [a,b]: value and first derivative at the midpoint, second derivative by an analytic bound
    y=arb((a+b)/2); d=arb((b-a)/2*1.0000001); w=acb(0,y); dd=acb(0,arb(0,d))
    if D%2: return m.E(w)+m.E(w,1)*dd+cb(d*d/2*(arb(4)/D).gamma()/D)      # |E''|<=int t^3 e^{-t^D}
    R=y+d; M=(1+(arb.pi()/2).sqrt()*(R.sqrt()+R*R.sqrt()))/2                  # |h''|<=M
    Y=box(a,b); return -(m.h(w)+m.dh(w)*dd+cb(M*d*d/2))/(Y*Y)
def count(D,Y,N):
    """zeros in Re w>0 from e(y)=-h(iy)/y^2 (odd: E(iy) from y=0; even: from y=y0 with a bound for y<y0), y up to Y; beyond Y: |h-1|<1"""
    m=mk(D); y0=0.0 if D%2 else 0.02
    E0=(1+arb(2)/D).gamma()/(2 if D%2 else 4)
    f=(lambda y: m.E(acb(0,y))) if D%2 else (lambda y: -m.h(acb(0,y))/(y*y))
    if D%2==0:
        # |e(y)/E0-1| <= (4/G1) (q)( |b0|+2|ln(iy/2)|+...)*a0*2 , q=y^2/4 , increasing in y on (0,0.02)
        q=arb(y0)**2/4; bd=q*m.a[0]*(abs(m.b[0])+2*abs((acb(0,arb(y0))/2).log()))*2/m.G1; assert bd<0.1
    g=[y0+(Y-y0)*(j/N) for j in range(N+1)]
    tot=arb(0); start=f(arb(g[0])); prev=start; mn=None
    assert start.real>0
    tot=(start).arg()
    for j in range(N):
        B=fbox(m,D,g[j],g[j+1]); assert (B/prev).real>0, ('box',D,g[j])
        nx=f(arb(g[j+1])); assert (B/nx).real>0
        r=nx/prev; assert r.real>0; tot+=r.arg()
        y=box(g[j],g[j+1]); lo=abs(B)/E0 if (y*y*E0<1) else abs(B)*y*y
        v=float(lo.lower()); mn=(v,g[j]) if mn is None or v<mn[0] else mn
        prev=nx
    # end: |h(iY')-1|<=c/Y'^2 <1 for Y'>=Y is supplied by the caller; then arg e -> -pi mod 2pi
    e=(-prev).arg() # arg of h at Y
    n=-(tot-e+0)/arb.pi() # theta(inf)=tot-e
    N0=n-1
    return N0,mn
def endbound(D):
    # h(w)=1+w^{-2} int k'''' e^{-wt}, k=t e^{-t^D} (odd D): L1 norm of k'''' by absolute values of all coefficients
    # k = t e^{-t^D}; represent derivative as sum c_{p} t^p e^{-t^D}
    c={1:1}
    for _ in range(4):
        d={}
        for p,v in c.items():
            if p: d[p-1]=d.get(p-1,0)+v*p
            d[p+D-1]=d.get(p+D-1,0)-v*D
        c={p:v for p,v in d.items() if v}
    return sum((abs(v)*(arb(p+1)/D).gamma()/D for p,v in c.items()),arb(0))
if __name__=='__main__':
    B3=endbound(3); print('D=3: |h-1| <= %.1f/y^2'%float(B3.upper())); assert B3<24**2
    n,mn=count(3,24.0,2400); print('D=3 zeros in Re w>0:',n.str(8),' min |h|/min(1,y^2 E0) on boxes: %.4f near y=%.2f'%mn)
    ok3=abs(n)<0.01
    n4,mn4=count(4,14.0,1400); print('control D=4 zeros (end at y=14 numerical):',n4.str(8),'min %.4f near %.2f'%mn4)
    n5,mn5=count(5,16.0,1600); print('control D=5 zeros (end at y=16 numerical):',n5.str(8),'min %.4f near %.2f'%mn5)
    good=[]; tab=[]; ctrl=False
    from cmath import exp
    for D in range(3,DMAX+1):
        m=mk(D); best=None
        for st in ([c2 for c2 in ({4:0.625+8.396j}.get(D),) if c2] or [])+[0.6+5.3j,1.0+6.0j,1.5+6.7j,2.0+7.4j,2.4+7.8j,2.8+7.9j]:
            z=acb(st)
            for _ in range(25):
                if not (0.05<float(abs(z).mid())<11): break
                z=(z-m.h(z)/m.dh(z)); z=acb(z.real.mid(),z.imag.mid())
            else:
                if float(z.real)>0.02 and float(z.imag)>0.5: best=z; break
        if best is None: print('D',D,'no zero with Re w > 0 found'); continue
        z=best; r=arb(1)/1000; R=abs(z)+r
        M=(1+R) if D%2 else (1+(arb.pi()/2).sqrt()*(R.sqrt()+R*R.sqrt()))/2
        if abs(m.h(z))+M*r*r/2 < abs(m.dh(z))*r and z.real>r:
            if D==3: ctrl=True
            else: good.append(D); tab.append((D,round(float(z.real),5),round(float(z.imag),5)))
    print('certified zero with Re w>0 for D =',good[0],'..',good[-1],'number',len(good)); 
    for i in range(0,len(tab),5): print('  ',tab[i:i+5])
    okc=bool(abs(n4-2)<0.01) and bool(abs(n5-2)<0.01); okm=bool(arb(mn[0])>=0.73)
    print('smallest |g|/min(|Z|,|a|) on the cut for D=3, sqrt|Z| <= 24 C^(1/3): at least 0.73:',okm,'; control D=3 without certificate:',not ctrl)
    if ok3 and okm and okc and not ctrl and good==list(range(4,DMAX+1)): print('RESULT minimal D=3 zeros=0 ; unstable for every D=4..%d ; controls D=4,5 zeros=2, D=3 without certificate'%DMAX)
    else: print('RESULT minimal FAILED'); sys.exit(1)
