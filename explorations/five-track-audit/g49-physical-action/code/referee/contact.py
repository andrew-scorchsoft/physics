# Independent w^4 disk with momenta along common (D5/D9-type) directions. alpha'=1.
# Matter correlator <G(z)G(w) Phi1 Phi2 Phi3 Phi4>, Phi=Delta S e^{ikX}; relative sign of twist part and
# momentum part fixed by the z->w limit of G G, so no PCO/cocycle sign is put in by hand.
from mpmath import *
mp.dps=20
K=lambda x: ellipk(x); El=lambda x: ellipe(x)
F2=lambda x:(pi/(2*K(x)))**2            # quantum twist correlator (4 ND directions)
# cycle condition int_{D3 segment} <dX(z) dX(w)> dz=0 at w=1 -> Ahat; check against closed form E/2K
def Ahat_num(x):
    J0=quad(lambda s:2/sqrt(1-x*sin(s)**2),[0,pi/2]); J1=quad(lambda s:2/(1-x*sin(s)**2)**1.5,[0,pi/2])
    return (1-x)/2*J1/J0
for x in (0.2,0.7,0.95): print('Ahat',x,nstr(Ahat_num(mpf(x)),12),nstr(El(x)/(2*K(x)),12))
# second check: the same A must kill the cycle for a generic w (not only w=1)
def cyc(x,w,L=mpf(10)**9):
    A=-L*El(x)/(2*K(x))
    f=lambda s:(lambda z:2/sqrt((1-z)*(L-z))*((( z*(z-x)*(w-1)*(w-L)+w*(w-x)*(z-1)*(z-L))/2)/(z-w)**2+A))(x*sin(s)**2)
    return quad(f,[0,pi/4,pi/2])/quad(lambda s:abs(f(s)),[0,pi/4,pi/2])
print('cycle residual, generic w:',nstr(cyc(mpf('0.4'),mpf('2.3')),5),nstr(cyc(mpf('0.4'),mpf('0.8')),5))
Ah=lambda x: El(x)/(2*K(x)); h=lambda x:(1-x)/2-Ah(x)
# use y=log-like map near x=1 : x=1-exp(-y)
def I(f):
    a=quad(f,[0,0.01,0.1,0.5]); 
    b=quad(lambda y:f(1-exp(-y))*exp(-y),[log(2),2,5,10,20,40]); return a+b
H=quad(lambda x:h(x)/(x*(1-x))*F2(x),[0,.1,.5,.9,.99,.999,1-mpf(10)**-6])
print('H up to 1-1e-6:',nstr(H,10),' boundary form (F2(1-eps)-1)/2:',nstr((F2(1-mpf(10)**-6)-1)/2,10),' -> exact H=-1/2, remainder (pi/2K)^2 ~ (pi/ln(16/eps))^2 ->0')
# finite-momentum amplitude, both PCO placements; s,t<0 : converges at x->1; subtract x->0 poles analytically
def Mell(f,s,t,n):
    """int_0^1 x^{-s-n}(1-x)^{-t} f(x) dx, f analytic at 0, s<0 small; f may be ~1/(1-x)/log^2 at 1"""
    c=taylor(f,0,3); X=mpf('0.3')
    p=lambda x:sum(ci*x**i for i,ci in enumerate(c))
    g=lambda x:(1-x)**(-t)*f(x)
    c=taylor(g,0,4); 
    r=sum(ci*X**(i+1-s-n)/(i+1-s-n) for i,ci in enumerate(c))
    r+=quad(lambda x:x**(-s-n)*(g(x)-sum(ci*x**i for i,ci in enumerate(c))),[X/50,X]) 
    r+=quad(lambda x:x**(-s-n)*g(x),[X,0.6])
    # 1-x = e^{-y}
    r+=quad(lambda y:(1-exp(-y))**(-s-n)*g_y(f,y,t),[-log(mpf('0.4')),3,8,20,40,80,200,1000,mpf(6000)])
    return r
def g_y(f,y,t):  # e^{-y} e^{ty} f(1-e^{-y})
    return exp((t-1)*y)*f.at(y)
class Fn:
    def __init__(s,num): s.num=num        # num(x,Ah): f = num * F2 
    def __call__(s,x): return s.num(x,1-x,Ah(x))*F2(x)
    def at(s,y):
        if y<30:
            return s(1-exp(-y))
        e=exp(-y); KK=(log(4)+y/2); EE=1; return s.num(1-e,e,EE/(2*KK))*(pi/2/KK)**2
def amp(s,t):
    u=-s-t
    M13={'C3':Mell(Fn(lambda x,e,A:-u/2/e),s,t,1),
         'C2':Mell(Fn(lambda x,e,A:-u/2-(e/2-A)/e),s,t,1),
         'C1':Mell(Fn(lambda x,e,A:(-u/2*x+(e/2-A))/e),s,t,1)}
    M12={'C3':Mell(Fn(lambda x,e,A:(-s/2-A)/e),s,t,2),
         'C2':Mell(Fn(lambda x,e,A:-s/2-A/e),s,t,2),
         'C1':Mell(Fn(lambda x,e,A:-s/2/e),s,t,1)}
    return M13,M12
PQ={'C1':(1,0),'C2':(0,1),'C3':(1,1)}
for s,t in ((-.05,-.08),(-.01,-.02),(-.002,-.003)):
    s,t=mpf(s),mpf(t);u=-s-t
    a,b=amp(s,t)
    for c in ('C1','C2','C3'):
        P,Q=PQ[c]; ex=Q*(u-t)/(4*s)
        print(f's={nstr(s,3)} t={nstr(t,3)} {c}(P,Q)={P,Q}  M13={nstr(a[c],8)} -M12={nstr(-b[c],8)}  M13-gauge exch={nstr(a[c]-ex,6)}  -(2P-Q)/4={-(2*P-Q)/4} -(3Q-2P)/4={-(3*Q-2*P)/4}')
