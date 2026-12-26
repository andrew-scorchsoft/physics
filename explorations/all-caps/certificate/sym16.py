# (a) eq.(16) of PROOF.md derived from the delta variables; (b) c = n C/(W R) and h = S (z-v)/(R W); (c) Lemma 10 source
from sympy import *
Q,y,z0,X,k0,dv,K=symbols('q y z0 X k0 dv K',positive=True); s=1/k0; z=k0*y+z0; w=y+z; q=Q; v=(1-q**2)/2; E=1/q**2; g=(v+y)*E
a=(1+y-v)/q; n=(v+y)/q; P=2*y-n**2; U=z-v; N=P+U
dy=(X-g)*dv; ddv=dv*(k0*(X-g)-1)
Fv=U; Fy=2*y-w*g; zp=2*z-k0*w*g; FX=-g**2-(4*v+2*y)*E+X*(3-g-w*E)+k0*X*(g-X)
Dt=lambda f:q*(diff(f,Q)*(-Fv/q)+diff(f,y)*Fy+diff(f,z0)*2*z0+diff(f,X)*FX+diff(f,dv)*ddv)
Wy=U*dy-Fy*dv; M=k0*Wy-2*z0*dv; W=Wy/q; Om=-n*M/(W*U)
ok=lambda nm,e: print('%-60s'%nm,cancel(together(e))==0,flush=True)
ok("(z-v)_tau/(z-v)-W_tau/W = -(P/n)Om-2a+4n", Dt(U)/U-Dt(W)/W+P/n*Om+2*a-4*n)
ok("Om equation", Dt(Om)-(k0*n*(n*q+w)/U+Om*(3*q-k0*n-2*a+4*n+N/n-2*q*zp/U)-P/n*Om**2))
# r_n, r_a
A,B,MM=symbols('a n m'); RR=(1/A)*((A**2-B**2)*MM**2/B**2+(1-2*B**2)*MM+2*B**2); T=symbols('T')
R1=RR.subs(MM,T*B**2); r=((A**2-B**2)*T**2+(1-2*B**2)*T+2)   # r(t)/cos^2 t, T=tan t
ok("r_n",(B*diff(RR,B)/RR).subs(MM,T*B**2)-(4-4*B**2*T-2*A**2*T**2)/r)
ok("r_a",(B*diff(RR,A)/RR).subs(MM,T*B**2)-(B/A)*((A**2+B**2)*T**2-(1-2*B**2)*T-2)/r)
# c = n m_a/R, m_a=C/W, C=R dq-q_tau dm, S=R da-P dm ; h=1-cP/n
R,da,dq,dm,u,p,nn=symbols('R da dq dm u p nn',nonzero=True); WW=p*dq+u*da; C=R*dq+u*dm; S=R*da-p*dm; c=nn*C/(WW*R)
ok("h=S(z-v)/(R W)",1-c*p/nn-S*u/(R*WW))
# c equation assembled: c_tau/c = N/n+(z-v)_tau/(z-v)+H_tau/H-W_tau/W-R_tau/R, H=C/(z-v), H_tau from sym.py
c_,Rm,rn,ra,O,Nn,Pn,un=symbols('c Rm r_n r_a Om Nn Pn un'); a_,n_=symbols('a_ n_')
rate=c_*(Nn+(-Pn*O-2*a_+4*n_)+Rm-(Rm+Pn*ra+Nn*rn))+(rn+ra+O)
ok("c equation",rate.subs(Nn,Pn+un)-((1-c_*Pn)*(rn+ra+O)-c_*(2*a_-4*n_-Nn+un*rn)).subs(Nn,Pn+un))
