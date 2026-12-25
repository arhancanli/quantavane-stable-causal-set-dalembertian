# Section 9, table: lower bounds for the number of pairs of zeros of the minimal operator, D = 4..12, in ball arithmetic.
# h_D(w) = E[phi(w T)] as in Lemma 4. The program looks for zeros with Re w > 0, Im w > 0 by Newton's method from a list of starting points and
# certifies each of them by Rouche's theorem in |w-c| < 1/1000. Discs of different zeros are disjoint. It does not show that there are no others.
# The number floor(D/2)-1 is the one that follows if the pattern of Table 1 of arXiv:1411.6513 (2 <= D <= 7) goes on for all D.
# Control: for D = 3 (Theorem 5) no zero may be certified.
import sys
from flint import arb,acb,ctx
ctx.prec=300
def ser(D):
    if D%2:
        N=520; c=[]; f=arb(1)
        for n in range(N):
            if n: f=f*n
            c.append((arb(n+2)/D).gamma()/D/f*(-1)**n)
        def F(w):
            R=w.abs_upper(); assert R<48; e=acb(0); d=acb(0)
            for k in range(N-1,-1,-1): d=d*w+e; e=e*w+c[k]
            q=(arb(N+3)/D)**(arb(1)/D)*R/(N-2); assert q<arb(1)/2       # ratio of consecutive terms of e and of e'
            t=(abs(c[N-1])*R**(N-2)*(R+N)*N*2).upper(); E=acb(arb(0,t),arb(0,t)); e+=E; d+=E
            return w*w*e, 2*w*e+w*w*d
        return F
    N=230; a=[]; b=[]; f1=arb(1); f2=arb(2); G1=(1+arb(2)/D).gamma()
    for k in range(N):
        if k: f1*=k; f2*=(k+2)
        u=1+arb(2*k+4)/D; a.append(u.gamma()/(f1*f2)); b.append(arb(k+1).digamma()+arb(k+3).digamma()-2*u.digamma()/D)
    def F(w):
        R=w.abs_upper()/2; assert R<24; q=w*w/4; L=2*(w/2).log(); h=acb(0); d=acb(0)
        for k in range(N-1,-1,-1): t=a[k]*(b[k]-L); h=h*q+t; d=d*q+(2*k+4)*t-2*a[k]
        k=N-1; r=(1+arb(2*k+6)/D)**(arb(2)/D)*R*R*2/((k+1)*(k+3)); assert r<arb(1)/2
        t=(a[k]*R**(2*k+4)*(3*(arb(2*k+7).log()+1)+2*abs(R.log())+4)*(2*k+6)*2).upper(); E=acb(arb(0,t),arb(0,t))
        return q*G1-q*q*h+E, (2*q*G1-q*q*d+E)/w
    return F
r=arb(1)/1000; got=[]; NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 12
for D in range(3,NMAX+1):
    F=ser(D); Z=[]
    for j in range(6):
        for x in (0.3,1.2,2.3):
            z=acb(x,(8.4 if D%2==0 else 7.9)+6.4*j)
            try:
                for _ in range(14):
                    h,d=F(z); s=h/d; z=z-s; z=acb(z.real.mid(),z.imag.mid())
                h,d=F(z)
            except AssertionError: continue
            R=abs(z)+r; M=(1+R) if D%2 else (1+(arb.pi()/2).sqrt()*(R.sqrt()+R*R.sqrt()))/2
            if abs(h)+M*r*r/2<abs(d)*r and z.real>r and z.imag>r and all(abs(z-y)>4*r for y in Z): Z.append(z)
    Z.sort(key=lambda z: float(z.imag)); p=D//2-1
    print('D=%d certified pairs: at least %d ; floor(D/2)-1 = %d'%(D,len(Z),p),[(round(float(z.real),4),round(float(z.imag),4)) for z in Z],flush=True)
    got.append(len(Z))
want=[0,1,1,2,2,4,3,5,5,6][:NMAX-2]; ok=got==want
print('RESULT pairs D=4..12: at least 1,1,2,2,4,3,5,5,6 ; control D=3 gives none' if ok and NMAX==12 else 'RESULT pairs FAILED or shortened: %s'%got)
sys.exit(0 if ok else 1)
