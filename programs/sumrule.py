# Proposition 1 (sum rule), numerical test in double precision, and the numbers of zeros of the minimal operators by the argument principle.
# (1/pi) int_0^oo ln|h(iy)| dy = sum of Re w over the zeros with Re w > 0, in units w = C_D^(-1/D) sqrt(Z). h as in Lemma 4.
# The zeros are those that pairs.py certifies. Control: with one zero left out the two sides must differ.
import sys
import numpy as np
from scipy.special import kv
s=np.linspace(-4.2,1.72,1800); ds=s[1]-s[0]; xi=np.exp(np.pi/2*np.sinh(s)); wt=np.exp(-xi)*xi*np.pi/2*np.cosh(s)*ds
def phi(x,odd):
    small=abs(x)<1e-3; y=np.where(small,1,x)
    if odd: return np.where(small,x*x/2-x**3/3,1-(1+y)*np.exp(-y))
    return np.where(small,x*x/4,1-y*y/2*kv(2,y))
Z={3:[],4:[.62444],5:[.77178],6:[1.7702,.8126],7:[1.3975,.6107],8:[2.2378,1.8062,1.0919,.2929],9:[1.6801,1.2861,.6176],10:None,11:[1.8277,1.6898,1.2325,.6688,.0549],12:None}
want={3:0,4:2,5:2,6:4,7:4,8:8,9:6,10:12,11:10,12:14}; ok=True
for D,z in Z.items():
    T=xi**(1/D); y=np.concatenate([np.geomspace(1e-5,.05,400),np.linspace(.05,70,4000)[1:]])
    h=np.array([(wt*phi(1j*u*T,D%2)).sum() for u in y]); L=np.log(abs(h)); I=((L[1:]+L[:-1])/2*np.diff(y)).sum()/np.pi
    a=np.unwrap(np.angle(h)); N=-1-(a[-1]-np.angle(h[-1])-a[0])/np.pi
    good=abs(N-want[D])<.05; line='D=%d zeros off the cut %.3f, integral %.4f'%(D,N,I)
    if z is not None:
        S=2*sum(z); good=good and abs(I-S)<.02; line+=', sum over the zeros of pairs.py %.4f'%S
        if z: good=good and abs(I-S+2*max(z))>.1
    ok=ok and good; print(line,good)
print('RESULT sumrule numerical: both sides agree ; zeros 0,2,2,4,4,8,6,12,10,14 for D=3..12 ; control fails as it must' if ok else 'RESULT sumrule FAILED')
sys.exit(0 if ok else 1)
