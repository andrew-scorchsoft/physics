# Independent computer-algebra derivation of the scaled system from the structure equations (1),
# the mode system (6), and definitions (8),(14),(15),(16). Exact (sympy), no floats.
from sympy import *
v,y,z,q_,k0,s=symbols('v y z q k0 s',positive=True)
# ---- basic variables as functions of (v,y,z) with q=sqrt(1-2v)
q=sqrt(1-2*v); E=1/(1-2*v); g=(v+y)*E; w=y+z
a=(1+y-v)/q; n=(v+y)/q; P=2*y-n**2; N=P+z-v
def Dx(f): # along a LINEAR star: d mu = k0 dx
    return diff(f,v)*(z-v)+diff(f,y)*(2*y-w*g)+diff(f,z)*(2*z-w*g*k0)
def D(f): return q*Dx(f)       # d/dtau
def ck(name,e): 
    r=simplify(e); print(name, 'OK' if r==0 else 'FAIL '+str(r)); return r==0
ck('(3) da',D(a)-P); ck('(3) dn',D(n)-N); ck('P=a^2-1-2n^2',a**2-1-2*n**2-P); ck('q=a-n',a-n-q)
# ---- mode system (6) from (5): zeta'=k0 psi, (b psi)'=-b Gam zeta ; b=(eps+p)e^{lam+3nu}/r^3
psi,zeta,f=symbols('psi zeta f')   # f=e^nu/r^3 ; f'=(g-3) f
Gam=g**2+(4*v+2*y)*E
# w=4pi r^2(eps+p): b ~ w E^{1/2} e^{3nu}/r^5.  (ln b)'
lnw=Dx(w)/w; lnb=lnw+Dx(E)/(2*E)+3*g-5
psip=-Gam*zeta-lnb*psi
def Dm(F): return q*(Dx(F)+diff(F,psi)*psip+diff(F,zeta)*k0*psi+diff(F,f)*(g-3)*f)
A=w*f/q*psi; B=f*(psi-g*zeta)
ck('(6) A',Dm(A)-((P/n-2*a)*A+w*(4-P/(n*q))*B))
ck('(6) B',Dm(B)-(-((a+n)/n)*A+(a*w/(n*q))*B))
# ---- (9): t eq.
K0=(a**2-1-2*a*n)/(n*q); K=K0+a/(n*q)*A/B
r_K=((1+2*y)*K**2+(1-2*n**2)*K+2)     # r/cos^2
# tan t =K => t'=K'/(1+K^2);  sin2t/cos^2 = 2K
ck('(9)',Dm(K)-(r_K/a-N/n*2*K))
print('--- (16)')
# ---- (16).  coordinates (a,n) (z replaced by Z(a,n)); d_n: at fixed a; d_a: at fixed q=> d/da|_n + d/dn|_a
aa,nn,Z,Za,Zn,Zaa,Zan,Znn,t,ta,tn,taa,tan_,tnn,kk=symbols('a n Z Z_a Z_n Z_aa Z_an Z_nn t t_a t_n t_aa t_an t_nn k0')
# here _a means d_a (fixed q), _n means d_n (fixed a). They commute.
qq=aa-nn; yy=(aa**2-nn**2-1)/2; vv=(1-qq**2)/2; PP=aa**2-1-2*nn**2; ww=yy+Z; gg=nn/qq
def da(F): return diff(F,aa)+diff(F,nn)+diff(F,Z)*Za+diff(F,Za)*Zaa+diff(F,Zn)*Zan+diff(F,t)*ta+diff(F,ta)*taa+diff(F,tn)*tan_
def dn(F): return diff(F,nn)+diff(F,Z)*Zn+diff(F,Za)*Zan+diff(F,Zn)*Znn+diff(F,t)*tn+diff(F,ta)*tan_+diff(F,tn)*tnn
ck('d_a P=2a-4n',da(PP)-(2*aa-4*nn)); ck('d_a v',da(vv)); ck('d_a y=q',da(yy)-qq); ck('d_a g=1/q',da(gg)-1/qq)
Zp=2*Z-ww*gg*kk         # z' on the linear star
rr=(1+2*yy)*sin(t)**2+(1-2*nn**2)*sin(t)*cos(t)+2*cos(t)**2
NN=PP+Z-vv
Th=rr/aa-NN/nn*sin(2*t)
def Dt(F): return PP*da(F)+(Z-vv)*dn(F)
# identities:  I1: Dt(Z)=q Zp ;  I2: Dt(t)=Th.  Solve for Z_n, t_n; differentiate by d_a to get Dt(Za), Dt(ta)
Znv=(qq*Zp-PP*Za)/(Z-vv); tnv=(Th-PP*ta)/(Z-vv)
# d_a[P Za+(Z-v) Zn] = d_a P Za + P Zaa + Za Zn + (Z-v) Zan   => Dt(Za)= d_a(q Zp) - d_aP Za - Za Zn
DZa=(diff(qq*Zp,aa)+diff(qq*Zp,nn)+diff(qq*Zp,Z)*Za)-(2*aa-4*nn)*Za-Za*Znv
Dta=(diff(Th,aa)+diff(Th,nn)+diff(Th,Z)*Za+diff(Th,t)*ta)-(2*aa-4*nn)*ta-Za*tnv
# Om=-n Za/(Z-v);  c=a(n ta+sin2t)/r
Om,c=symbols('Om c')
OmE=-nn*Za/(Z-vv); cE=aa*(nn*ta+sin(2*t))/rr
def Dtot(F): # total derivative along star with Dt(Za),Dt(ta) inserted
    return diff(F,aa)*PP+diff(F,nn)*NN+diff(F,Z)*qq*Zp+diff(F,t)*Th+diff(F,Za)*DZa+diff(F,ta)*Dta
subs_={Za:-Om*(Z-vv)/nn}
sub2={ta:(c*rr/aa-sin(2*t))/nn}
rn=(4*cos(t)**2-4*nn**2*sin(t)*cos(t)-2*aa**2*sin(t)**2)/rr
ra=nn/aa*((aa**2+nn**2)*sin(t)**2-(1-2*nn**2)*sin(t)*cos(t)-2*cos(t)**2)/rr
h=1-c*PP/nn
dOm=kk*nn*(nn*qq+ww)/(Z-vv)+Om*(3*qq-kk*nn-2*aa+4*nn+NN/nn-2*qq*Zp/(Z-vv))-PP/nn*Om**2
dc=h*(rn+ra+Om)-c*(2*aa-4*nn-NN/nn+(Z-vv)/nn*rn)
T_=symbols('T_')
def trig0(e):
    e=e.rewrite(tan) if False else e
    e=expand_trig(e).subs({sin(t):T_*cos(t)}); 
    e=e.subs(cos(t),1/sqrt(1+T_**2)); return simplify(e)
ck('(16) Om',(Dtot(OmE)).subs(subs_)-dOm)
e=(Dtot(cE)-dc.subs(c,cE).subs(Om,OmE))
print('(16) c', trig0(e))
# (15)
H1=nn**2*tnv+nn*sin(2*t)
print('(15)', trig0(H1.subs(sub2)-nn**2*rr*h/(aa*(Z-vv))))
# Lemma 10 identity
be=aa**2-1; K_=tan(t)
T1c=2*be*cos(t)**2+2*nn**2*(1-be)*sin(t)*cos(t)-sin(t)**2*(aa**2*be-4*aa**2*nn**2+2*nn**4)
R1c=nn**2*rr/aa   # R1 cos^2 : R1=n^2 r/(a cos^2 t)
dh=-(dc*PP/nn+c*((2*aa*PP-4*nn*NN)/nn-PP*NN/nn**2))
rhs=-h*(PP/nn)*(rn+ra+Om)+(1-h)*(Z-vv)*2*nn*T1c/(aa*PP*R1c)
print('Lemma10', trig0(dh-rhs))
print('dP at P=0', factor(simplify((2*aa*PP-4*nn*NN).subs(aa,sqrt(1+2*nn**2))+4*nn*(Z-vv.subs(aa,sqrt(1+2*nn**2))))))
