from sympy import *
v,y,z,k0,k,s=symbols('v y z k0 k s',positive=True)
A,B,t,om,c,th=symbols('A B t Om c theta')
q=sqrt(1-2*v);E=1/(1-2*v);g=(v+y)*E;w=y+z
a=(1+y-v)/q;n=(v+y)/q;P=a**2-1-2*n**2;N=P+z-v
def D(f,kk=k): # d/dx
    return diff(f,v)*(z-v)+diff(f,y)*(2*y-w*g)+diff(f,z)*(2*z-kk*w*g)
import random
def zero(e,name,cnt=6):
    fs=sorted(e.free_symbols,key=str);m=0
    f=lambdify(fs,e,'mpmath')
    import mpmath as mp; mp.mp.dps=40
    for _ in range(cnt):
        val={v:mp.mpf(random.uniform(.05,.4)),y:mp.mpf(random.uniform(.05,.6)),z:mp.mpf(random.uniform(.5,1.2))}
        m=max(m,abs(f(*[val.get(x,mp.mpf(random.uniform(.2,2))) for x in fs])))
    print(name,'OK' if m<1e-25 else 'FAIL',mp.nstr(m,5))
zero(q*D(a)-P,'da');zero(q*D(n)-N,'dn')
# mode: d zeta=psi k dx ; (b psi)'=-b Gam zeta ; x-explicit via r, F
r,F,ps,ze=symbols('r F psi zeta',positive=True)
b=w/(4*pi*r**2)*F**3/q/r**3; Gam=g**2+(4*v+2*y)*E
def D2(f,kk=k):
    dps=-Gam*ze-ps*( D2b )
    return D(f,kk)+diff(f,r)*r+diff(f,F)*F*g+diff(f,ps)*dps+diff(f,ze)*ps*kk
D2b=(D(b)+diff(b,r)*r+diff(b,F)*F*g)/b
f_=F/r**3
Ae=w*f_/q*ps; Be=f_*(ps-g*ze)
zero(q*D2(Ae)-((P/n-2*a)*Ae+w*(4-P/(n*q))*Be),'dA')
zero(q*D2(Be)-(-(a+n)/n*Ae+a*w/(n*q)*Be),'dB')
zero(q*Ae-w*Be-w*f_*g*ze,'(7)')
X=ps/ze
zero(D2(X)-(-Gam+X*(3-g-w*E)+k*X*(g-X)),'G08')
K0=(a**2-1-2*a*n)/(n*q); K=K0+a/(n*q)*Ae/Be
rK=(1+2*y)*K**2+(1-2*n**2)*K+2
# dt/dtau = cos^2 dK/dtau = r/a - 2N/n sin cos
zero(q*D2(K)-(rK/a-2*N/n*K),'(9)')
# variations: dv,dy with dz=k0dy
dv,dy=symbols('dv dy',positive=True)
yp=2*y-w*g; zp=2*z-k0*w*g
ddv=k0*dy-dv; ddy=diff(yp,v)*dv+(diff(yp,y)+k0*diff(yp,z))*dy
def D3(f): return D(f,k0)+diff(f,dv)*ddv+diff(f,dy)*ddy
da=(dy+g*dv)/q; Bv=dy/w
zero(diff(a,v)*dv+diff(a,y)*dy-da,'qda')
zero(q*D3(da)-((P/n-2*a)*da+w*(4-P/(n*q))*Bv),'dA var')
zero(q*D3(Bv)-(-(a+n)/n*da+a*w/(n*q)*Bv),'dB var')
W1=(z-v)*dy-yp*dv; M1=(z-v)*k0*dy-zp*dv
zero(D3(W1)-((diff(yp,y)-1-k0*g)*W1+2*(z-k0*y)*q*da),'W1')
zero(D3(M1)-((1-k0*g)*M1-k0*(g+w*E)*W1),'M1')
zero(s*(2*z-w*g/s)+g*(z-v)-(2*s*z-n**2),'part5')
# Lemma4
J=Matrix([[-1,1/s],[diff(2*y-(1+1/s)*y*g,v),diff(2*y-(1+1/s)*y*g,y)]]).subs(y,s*v).subs(v,2*s/(s**2+6*s+1))
print(simplify(J.trace()),factor(simplify(J.trace()**2-4*J.det())))
F=(n**2+zp*0)
# (16): Z, m as functions; use geometric derivs from variations: d_a (fixed v)
T=symbols('T') # tan t
# geometric definitions: need dt variation: t_L function of (v,y) -> derive (16) formally
fa,fn,Za,Zn,ma,mn,m=symbols('f_a f_n Z_a Z_n m_a m_n m')
aa,nn=symbols('aa nn',positive=True)
# work in (a,n) with functions Z(a,q), m(a,q)
Q=symbols('Q',positive=True)
Zf=Function('Z')(aa,Q);mf=Function('m')(aa,Q)
nq=aa-Q; yy=(aa**2-nq**2-1)/2; vv=(1-Q**2)/2; PP=aa**2-1-2*nq**2; ww=yy+Zf; gg=nq/Q; NN=PP+Zf-vv
S=mf/(nq**2)
R1=nq**2*((1+2*yy)*S**2+(1-2*nq**2)*S+2)/aa
da_=lambda f:diff(f,aa); dn_=lambda f:-diff(f,Q)
rhsZ=Q*(2*Zf-k0*ww*gg)
Om=-nq*da_(Zf)/(Zf-vv); cc=nq*da_(mf)/R1
flow=lambda f:PP*da_(f)+(Zf-vv)*dn_(f)
# d/dtau of Za: flow(da Z)= da(flowZ) - [da,flow]Z ; use substitution
Zq=solve(PP*da_(Zf)-(Zf-vv)*Symbol('Zq')-rhsZ,Symbol('Zq'))[0]
mq=solve(PP*da_(mf)-(Zf-vv)*Symbol('mq')-R1,Symbol('mq'))[0]
fl_Za=da_(rhsZ)-da_(PP)*da_(Zf)+da_(Zf)*Zq
fl_ma=da_(R1)-da_(PP)*da_(mf)+da_(Zf)*mq
z0,m0,za,maS=symbols('z0 m0 za maS')
def cl(e): return e.subs({Derivative(Zf,aa):za,Derivative(mf,aa):maS}).subs({Zf:z0,mf:m0})
ZA=Symbol('ZA');MA=Symbol('MA')
Omm=-nq*ZA/(Zf-vv); ccm=nq*MA/R1
def Dt(e): # e fn of aa,Q,Zf,mf,ZA,MA
    e=e.subs({Zf:z0,mf:m0})
    zz=z0
    return diff(e,aa)*PP-diff(e,Q)*(z0-vv)+diff(e,z0)*cl(rhsZ)+diff(e,m0)*cl(R1)+diff(e,ZA)*cl(fl_Za).subs({za:ZA,maS:MA})+diff(e,MA)*cl(fl_ma).subs({za:ZA,maS:MA})
Sg=m0/nq**2; den=((1+2*yy)*Sg**2+(1-2*nq**2)*Sg+2)
rn=(4-4*nq**2*Sg-2*aa**2*Sg**2)/den
ra=nq/aa*((aa**2+nq**2)*Sg**2-(1-2*nq**2)*Sg-2)/den
O=Omm.subs({Zf:z0});C=ccm.subs({mf:m0}); zv=z0-vv; N_=PP+zv; h=1-C*PP/nq; wz=yy+z0; zpx=2*z0-k0*wz*nq/Q
e1=Dt(Omm)-(k0*nq*(nq*Q+wz)/zv+O*(3*Q-k0*nq-2*aa+4*nq+N_/nq-2*Q*zpx/zv)-PP/nq*O**2)
e2=Dt(ccm)-(h*(rn+ra+O)-C*(2*aa-4*nq-N_/nq+zv/nq*rn))
def z2(e,name):
    import mpmath as mp
    fs=sorted(e.free_symbols,key=str);f=lambdify(fs,e,'mpmath');M=0
    for _ in range(6):
        d={'aa':random.uniform(1.1,1.4),'Q':random.uniform(.5,.9)}
        M=max(M,abs(f(*[mp.mpf(d.get(str(x),random.uniform(.5,2))) for x in fs])))
    print(name,'OK' if M<1e-25 else 'FAIL',mp.nstr(M,5))
z2(e1,'16a');z2(e2,'16b')
beta=aa**2-1
T1=2*beta+2*nq**2*(1-beta)*Sg-Sg**2*(aa**2*beta-4*aa**2*nq**2+2*nq**4)
R1s=nq**2*den/aa
e3=Dt(1-ccm*PP/nq)-(-h*PP/nq*(rn+ra+O)+(1-h)*zv*2*nq*T1/(aa*PP*R1s))
z2(e3,'Lemma10')
