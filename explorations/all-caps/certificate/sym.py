# Every identity the hand argument uses, checked symbolically with the original (unscaled) definitions.
from sympy import *
v,y,z0,X,k0,C,eta,dv=symbols('v y z0 X k0 C eta dv',positive=True); q=symbols('q',positive=True)
s=1/k0; z=k0*y+z0; w=y+z; E=1/(1-2*v); g=(v+y)*E
Fv=z-v; Fy=2*y-w*g; Fz0=2*z0; FX=-g**2-(4*v+2*y)*E+X*(3-g-w*E)+k0*X*(g-X)
# flow derivative (x), any function of (v,y,z0,X)
def Dx(f,ex=0): return diff(f,v)*Fv+diff(f,y)*Fy+diff(f,z0)*Fz0+diff(f,X)*FX+diff(f,dv)*ddv
dy=(X-g)*dv; dz=k0*dy                       # delta at fixed eps0
L=lambda f: diff(f,v)*dv+diff(f,y)*dy        # delta of a function of (v,y,z0)
ddv=L(Fv)
chk=lambda name,e: print('%-70s'%name, simplify(e.subs(q,sqrt(1-2*v)))==0,flush=True)
chk("X=g+dy/dv obeys the X equation: (dy)'=delta(y')", Dx(dy)-L(Fy))
chk("dz=k0 dy consistent with z': delta(z')=(dz)'", L(2*z-k0*w*g)-Dx(dz))
chk("z'=2z-k0 w g", k0*Fy+Fz0-(2*z-k0*w*g))
chk("(dv)'=dv(k0(X-g)-1)", ddv-dv*(k0*(X-g)-1))
Q=sqrt(1-2*v); a=(1+y-v)/Q; n=(v+y)/Q; Dt=lambda f:Q*Dx(f)
P=a**2-1-2*n**2; chk("a-n=q",a-n-Q); chk("a_tau=P",Dt(a)-P); chk("n_tau=P+z-v",Dt(n)-P-z+v); chk("q_tau=v-z",Dt(Q)-v+z)
da=X*dv/Q; chk("da=X dv/q",L(a)-da); chk("dq=-dv/q",L(Q)+dv/Q)
Wy=(z-v)*dy-Fy*dv; M=(z-v)*dz-(2*z-k0*w*g)*dv; W=P*L(Q)-(v-z)*L(a)
chk("W=Wy/q",W-Wy/Q); chk("M=k0 Wy-2 z0 dv",M-k0*Wy+2*z0*dv)
om=Wy/(2*s*z0*dv); chk("omega'=k0 X(1-om)-(g+wE)om",Dx(om)-(k0*X*(1-om)-(g+w*E)*om))
J=X*w/(g-X); m=n*(a**2-1-2*a*n)/Q-a*n*J/Q**2; K=m/n**2
A,B,MM,Kk=symbols('a n m K')   # a, n, m as independent variables
RR=(1/A)*((A**2-B**2)*MM**2/B**2+(1-2*B**2)*MM+2*B**2)
sub=lambda e: e.subs({A:a,B:n,MM:m},simultaneous=True)
R=sub(RR); chk("1+2y=a^2-n^2",1+2*y-a**2+n**2); chk("m_tau=R",Dt(m)-R)
chk("R=(n^2/a)[(1+2y)K^2+(1-2n^2)K+2]",R-n**2/a*((1+2*y)*K**2+(1-2*n**2)*K+2))
# f=S/P: f_tau=R_m f+2 n T W/(a P^2).  (dm)_tau = R_a da + R_n dn + R_m dm is just the chain rule.
b=A**2-1; PP=A**2-1-2*B**2; T=2*b+2*B**2*(1-b)*Kk-Kk**2*(A**2*b-4*A**2*B**2+2*B**4)
DA,DB,DM,zv=symbols('da dn dm zv'); S=RR*DA-PP*DM
dl=lambda e: diff(e,A)*DA+diff(e,B)*DB+diff(e,MM)*DM
ta=lambda e: diff(e,A)*PP+diff(e,B)*(PP+zv)+diff(e,MM)*RR
St=ta(RR)*DA+RR*dl(PP)-ta(PP)*DM-PP*dl(RR)
f=S/PP; ft=St/PP-S*ta(PP)/PP**2; WW=PP*(DA-DB)+zv*DA  # W=P dq-q_tau da, dq=da-dn, q_tau=-zv
print('f_tau=R_m f+2nTW/(aP^2):',simplify((ft-diff(RR,MM)*f-2*B*T.subs(Kk,MM/B**2)*WW/(A*PP**2)))==0,flush=True)
# H=dm+R dq/(z-v): H_tau=R_m H + R_a|_{q,m} W/(z-v) - R M/(z-v)^2
dzv=symbols('dzv'); zvt=symbols('zvt')      # delta(z-v), (z-v)_tau
DQ=DA-DB; H=DM+RR*DQ/zv; Ht=dl(RR)+(ta(RR)*DQ+RR*(-dzv))/zv-RR*DQ*zvt/zv**2
Raq=diff(RR,A)+diff(RR,B); MM2=zv*(-dzv)*(-1)+DQ*zvt  # M = (z-v)dz - z' dv ; see next line
print('H eq:',simplify(Ht-diff(RR,MM)*H-Raq*WW/zv+RR*MM2/zv**2)==0)
chk("M=(z-v)delta(z-v)+dq (z-v)_tau", M-((z-v)*(dz-dv)+L(Q)*Dt(z-v)))
print('R_a|q,m = (n/a)(-2a^2K^2-4n^2K+4)-R/a+2n^2K^2:',simplify((Raq-(B/A*(-2*A**2*Kk**2-4*B**2*Kk+4)-RR/A+2*B**2*Kk**2)).subs(Kk,MM/B**2))==0)
# scaled eta equation: eta=H D^2/(2 z0 dv s), D=k0(X-g)=Xi-G
D=k0*(X-g); h=symbols('h')
N1=2*y/(n*Q)+n/Q-2*a/Q; NK=D*N1+a*k0*X*w/(Q**2*n); chk("K=NK/D",K-NK/D)
Rm=(2*(1+2*y)*K+1-2*n**2)/a; chk("R_m",sub(diff(RR,MM))-Rm)
lam=2*(3-g-w*E-k0*X)+2*(1+2*y)/(a*Q)*(N1+a*w/(n*Q**2))+(1-2*n**2)/(a*Q)-1-D
# (log factor)' : D^2/(z0 dv) contributes 2D'/D-2-(k0(X-g)-1)
chk("lambda", 2*Dx(D)/D-2-(k0*(X-g)-1)+Rm/Q-lam)
