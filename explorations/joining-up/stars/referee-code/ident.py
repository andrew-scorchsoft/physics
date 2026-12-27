"""The two evolution equations the bounded check leans on (for c and h, from AC (16) and Lemma 10), re-derived here directly from dt/dtau=Theta
and dZ/dtau: d_a of each equation, then compared with the stated forms at random points in 40 digits. No small-step differences."""
import sympy as sp, random
a,n,t,z,ta,Om,k0=sp.symbols('a n t z ta Om k0',real=True)
q=a-n; v=(1-q**2)/2; y=(a**2-n**2-1)/2; P=2*y-n**2; D=z-v; N=P+D
r=(1+2*y)*sp.sin(t)**2+(1-2*n**2)*sp.sin(t)*sp.cos(t)+2*sp.cos(t)**2; Nn=sp.Symbol('N'); Th=r/a-Nn/n*sp.sin(2*t)
da=lambda e:sp.diff(e,a)+sp.diff(e,n)                 # fixed q: n moves with a
Za=-Om*D/n; Theta=Th.subs(Nn,N); tn=(Theta-P*ta)/D    # d/dtau = P d_a + D d_n
da_Th=da(Th).subs(Nn,N)+sp.diff(Th,Nn)*(da(P)+Za)+sp.diff(Th,t).subs(Nn,N)*ta
ta_dot=da_Th-da(P)*ta-(Za-da(v))*tn
c=a*(n*ta+sp.sin(2*t))/r
cd=sp.diff(c,a)*P+sp.diff(c,n)*N+sp.diff(c,t)*Theta+sp.diff(c,ta)*ta_dot
rn=(4*sp.cos(t)**2-4*n**2*sp.sin(t)*sp.cos(t)-2*a**2*sp.sin(t)**2)/r
ra=n/a*((a**2+n**2)*sp.sin(t)**2-(1-2*n**2)*sp.sin(t)*sp.cos(t)-2*sp.cos(t)**2)/r
h=1-c*P/n; e1=cd-(h*(rn+ra+Om)-c*(2*a-4*n-N/n+D/n*rn))
hd=-(cd*P/n+c*(2*a*P-4*n*N)/n-c*P*N/n**2); K=sp.tan(t); b=2*y+n**2
T1=2*b+2*n**2*(1-b)*K-K**2*(a**2*b-4*a**2*n**2+2*n**4); R1=n**2*r/(a*sp.cos(t)**2)
e2=hd-(-h*P/n*(rn+ra+Om)+(1-h)*D*2*n*T1/(a*P*R1)); H1=n**2*tn+n*sp.sin(2*t); e3=H1-n**2*r*h/(a*D)
print('dP/dtau - (2aP-4nN):',sp.simplify(sp.diff(P,a)*P+sp.diff(P,n)*N-(2*a*P-4*n*N)))
random.seed(1); m=[0,0,0]
for _ in range(20):
    s={a:random.uniform(.8,1.6),n:random.uniform(.05,.7),t:random.uniform(.5,2.5),z:random.uniform(.1,2),ta:random.uniform(-3,3),Om:random.uniform(.1,5)}
    s={k:sp.Rational(int(w*10**6),10**6) for k,w in s.items()}
    for i,e in enumerate((e1,e2,e3)): m[i]=max(m[i],abs(sp.N(e.subs(s),40)))
print('largest mismatch in the equations for c, h and H1:',*[sp.N(x,3) for x in m])
