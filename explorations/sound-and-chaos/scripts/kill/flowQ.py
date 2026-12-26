# Nonlinear SOURCED flows, n=2,d=3: independent shooting. Tests
#  (A) n cs^2 = 1 + min_{zeta(0)=1} E[zeta]/(n C0)      (B) vB^2 >= (3n-1)/(2n)J-(1-cs^2)H  (C) vB^2 vs (1+cs^2)/2 , (D) original bound
import numpy as np, sys
from scipy.integrate import solve_ivp
n,d=2,3
def model(k):
    if k=='cosh': g=1/np.sqrt(3); U=lambda p:-6*np.cosh(g*p); U1=lambda p:-6*g*np.sinh(g*p)
    if k=='quart+': U=lambda p:-6-p*p-0.4*p**4; U1=lambda p:-2*p-1.6*p**3
    if k=='quart-': U=lambda p:-6-p*p+0.1*p**4; U1=lambda p:-2*p+0.4*p**3
    if k=='steep': g=0.95; U=lambda p:-6*np.cosh(g*p)+(3*g*g-1)*p*p; U1=lambda p:-6*g*np.sinh(g*p)+2*(3*g*g-1)*p
    return U,U1
def sol(k,ph,Q,a=0.0,B=0.0,full=False):
    U,U1=model(k); K=lambda p:np.exp(a*p)+ (B*B/(Q*Q) if Q else 0)*np.exp(-a*p); K1=lambda p:a*np.exp(a*p)-a*(B*B/(Q*Q) if Q else 0)*np.exp(-a*p)
    Xh=U(ph)+Q*Q*K(ph)/2; X1=U1(ph)+Q*Q*K1(ph)/2
    rb=Xh/n; Ch=-rb; eh=n*X1/Xh; uh=eh**2/(2*n)
    if Ch<=0: return None
    # start slightly inside with 1st order series:  y=[phi,re,r,lnq,C]
    h=1e-5
    y0=[ph-h*eh, -h*rb*eh, -h*rb, -h*uh, Ch+h*Q*Q*K(ph)]
    def rhs(b,y):
        p,re,r,l,C=y; q=np.exp(l); e=re/r; u=e*e/(2*n)
        return [e/b,(U1(p)+Q*Q*b**4*K1(p)/2)/(q*b**4),-(C+(d-u)*r)/b,u/b,-Q*Q*K(p)/q]
    b0=1e-4
    s=solve_ivp(rhs,[1-h,b0],y0,method='LSODA',rtol=1e-11,atol=1e-13,dense_output=True)
    y=s.y[:,-1]; e=y[1]/y[2]; # phi=al b+be b^2 (+O(b^3)); e=al b+2be b^2
    al=(2*y[0]-e)/b0; q0=np.exp(y[3]-e*e/(4*n)*1.0)
    C0=y[4]*q0; Chh=Ch*q0; qh=1/q0
    out=dict(al=al,C0=C0,Ch=Chh,qh=qh,H=C0/Chh,vB2=Chh/qh/(2*n))
    if full: out['s']=s; out['q0']=q0
    return out
def minE(o,N=3000):
    # FE minimisation in b of E[zeta]= int zeta^2 e.Le + b r e^2 zeta_b^2 , zeta(0)=1
    s,q0=o['s'],o['q0']; b0=1e-4
    g=np.concatenate([np.geomspace(b0,.02,N//2+1),np.linspace(.02,1-1e-5,N-N//2+1)[1:]])
    def fld(b):
        p,re,r,l,C=s.sol(b); return p,re/r,r,l,C
    mid=(g[1:]+g[:-1])/2; dx=np.diff(g)
    b=g; p,e,r,l,C=fld(b); q=np.exp(l)/1.0
    u=e*e/(2*n); dC=np.array([-Qg*Qg*Kg(pp)/qq for pp,qq in zip(p,q)])
    G=C*(n-1+u)-b*dC; G=G*q0    # C(n-1+u+w)
    pm,em,rm,lm,Cm=fld(mid); rm=rm*q0       # r->q f/b^d scales as q0
    pot=-n*np.diff(G)            # integrated e.Le over cell
    kin=mid*rm*em**2/dx
    M=np.zeros((3,N+1)); D=np.zeros(N+1); O=np.zeros(N)
    D[:-1]+=pot/3+kin; D[1:]+=pot/3+kin; O+=pot/6-kin
    from scipy.linalg import solveh_banded,solve_banded
    ab=np.zeros((3,N)); ab[1]=D[1:]; ab[0,1:]=O[1:]; ab[2,:-1]=O[1:]
    rh=np.zeros(N); rh[0]=-O[0]; z=solve_banded((1,1),ab,rh)
    E=D[0]+O[0]*z[0]
    # count negative pivots -> stability of source-preserving form
    piv=ab[1,0]; neg=int(piv<0)
    for i in range(1,N): piv=ab[1,i]-ab[0,i]**2/piv; neg+=piv<0
    # J and sqrt f trial
    f=r*b**d/np.exp(l)  ; f=f*q0**2; J=np.sum((C[1:]+C[:-1])/2*q0/o['Ch']*(f[:-1]-f[1:]))+ (1-f[0])*C[0]*q0/o['Ch']
    return E,neg,J
print('model a Q B phih | J_src/T | H  vB2  cs2 | cs2(min E) neg J | orig.bound  NEWbound  (1+cs2)/2')
for k,a,Qg,Bg in [z for z in [('cosh',0,0,0),('quart+',0,0,0),('quart-',0,0,0),('cosh',0.,1.0,0),('cosh',.6,1.0,0),('cosh',-1.,1.0,0),('quart+',1.,.7,0),('cosh',1.,.8,.8)] if z[2]]:
    Kg=lambda p:np.exp(a*p)+(Bg*Bg/(Qg*Qg) if Qg else 0)*np.exp(-a*p)
    for ph in [0.3,1.,3.,4.5]:
        h=3e-4; o=sol(k,ph,Qg,a,Bg,True); 
        if o is None: print(k,ph,'no horizon'); continue
        p,m=sol(k,ph+h,Qg,a,Bg),sol(k,ph-h,Qg,a,Bg)
        cs2=(1-np.log(p['C0']/m['C0'])/np.log(p['al']/m['al']))/n
        E,neg,J=minE(o); cm=(1+E/(n*o['C0']))/n
        H=o['H']; org=(n+1)/(2*n)-(n-1)/n*(H-1); new=(3*n-1)/(2*n)*J-(1-cs2)*H
        print('%-7s%5.1f%5.1f%4.1f%5.1f |%7.3f |%7.4f %7.5f %8.5f | %8.5f %d %6.4f | %8.5f %8.5f %8.5f %s'%(k,a,Qg,Bg,ph,4*np.pi*o['al']/o['Ch'],H,o['vB2'],cs2,cm,neg,J,org,new,(1+cs2)/2,('ORIG-VIOL ' if o['vB2']<org-1e-6 else '')+('NEW-VIOL ' if o['vB2']<new-1e-6 else '')+('CS-VIOL' if cs2>1-(n-1)/(n*H)+1e-6 else '')))
