# real-time check: is negative second variation <=> exponentially growing homogeneous mode?
from core import *
from scipy.optimize import brentq
def mode(U,U1,U2,n,ph,Om,L):
    d=n+1;u,u1,u2=U(ph),U1(ph),U2(ph);p=n*u1/u;px=n/(2*u)*(u2*p-u1*p*p/n);C=-u/n;nu=Om/C;h=1e-6
    y0=[ph-h*p,p-h*px,-h*p*p/(2*n),h*C+h*h/2*(-d*C),1.,-nu/h]  # chi=(-x)^nu -> chi_x=-nu/h
    def rhs(x,y):
        f,p,l,F,c,cx=y;q=np.exp(l);a=U(f);D=q*F;px=(U1(f)-p*a/n)/D;r=F*np.exp(-d*x);Fx=d*F+a/(n*q);rx=np.exp(-d*x)*a/(n*q)
        V=U2(f)*np.exp(-d*x)/q-(rx*p*p+2*r*p*px)/n
        return [p,px,p*p/(2*n),Fx,cx,(V*c+Om**2*np.exp((1-n)*x)/F*c-rx*cx)/r]
    S=solve_ivp(rhs,(-h,-L),y0,method='DOP853',rtol=1e-10,atol=1e-13);return S.t[-1],S.y[4,-1],S.y[5,-1],C
def scan(g,lo=1e-3,hi=8):
    o=np.linspace(lo,hi,33);v=[g(a) for a in o];return [brentq(g,o[i],o[i+1]) for i in range(32) if v[i]*v[i+1]<0]
def cosh(n,s,g,c4=0):
    d=n+1;B=(-s*(d-s)+n*d*g*g)/2
    return (lambda f:-n*d*np.cosh(g*f)+B*f*f+c4*f**4,lambda f:-n*d*g*np.sinh(g*f)+2*B*f+4*c4*f**3,lambda f:-n*d*g*g*np.cosh(g*f)+2*B+12*c4*f*f)
for ph in(.5,1,1.05,1.1,1.5,2.5):
    P=cosh(3,1,1.1)
    def g(Om): x,c,cx,C=mode(*P,3,ph,Om,8.); return np.exp(-x)*(3*c-cx)/2
    c,_=cs2(*P,3,1,ph,9.); print('Dirichlet n=3 cosh1.1 ph',ph,'cs2 %.4f'%c,'stable',stable(*P,3,1,ph,9.)[2],'growing Omega/(4piT):',[o/(-P[0](ph)/3) for o in scan(g)])
k=2/np.sqrt(3);P=(lambda f:-3*(3+np.cosh(k*f)),lambda f:-3*k*np.sinh(k*f),lambda f:-3*k*k*np.cosh(k*f))
for ph in(.3,1,2,4):
    S=sol(*P,3,ph,8.);x=S.t[-1];A=-(S.y[1,-1]-2*S.y[0,-1]);B=S.y[0,-1]+A*x;xi=B/A
    def g(Om): x,c,cx,C=mode(*P,3,ph,Om,8.);a=-(cx-2*c);b=c+a*x;return (b-xi*a)*np.exp(-2*x)
    print('1702.00017 model ph',ph,'growing Omega/(4piT):',[o/(-P[0](ph)/3) for o in scan(g)])
# Yang-Yuan: V_1 part (coefficient of 1/int_0^{zH}) for A=-a z^2, their d=3
z=np.linspace(.2,1.5,5);d=3;a=.3
from scipy.integrate import quad
w=lambda z:-a*z*z-np.log(z);w1=-2*a*z-1/z;w2=-2*a+1/z**2;G=np.array([quad(lambda y:np.exp(-d*w(y)),0,t)[0] for t in z]);G1=np.exp(-d*w(z));G2=-d*w1*G1
V=lambda g,g1,g2:-np.exp(-2*w(z))/2*(2*d*g*w2+2*d*d*g*w1**2+3*d*g1*w1+g2)
for zH in(1.5,2,3):
    I=quad(lambda y:np.exp(-d*w(y)),0,zH)[0];print('Yang-Yuan V(z) at zH',zH,V(1-G/I,-G1/I,-G2/I).round(4))
