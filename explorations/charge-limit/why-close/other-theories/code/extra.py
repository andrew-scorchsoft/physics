import sympy as sp
# dust identities, checked on a generic static spherical metric with free functions, by eliminating second derivatives
r=sp.symbols('r',positive=True); al,k,k1,k2=sp.symbols('alpha k k1 k2',positive=True); s,s1,s2,c0=sp.symbols('s s1 s2 c0')
L,F,B=[sp.Function(x)(r) for x in 'LFB']   # ln N, phi, g_rr=B^2
lap=lambda f:sp.diff(r**2*sp.diff(f,r)/B,r)/(r**2*B); d=lambda f,g:sp.diff(f,r)*sp.diff(g,r)/B**2
L2,F2=sp.symbols('L2 F2'); N=sp.exp(L)
def chk(beta):
    A=N*sp.exp(beta*F)/k; E2=sp.exp(-2*al*F)*d(A,A)/N**2
    eqN=lap(N)/N-(3+E2+s); eqF=lap(F)+d(L,F)-al*E2-beta*s
    # Maxwell with charge density k s e^{-beta phi}
    eqA=sp.exp(-2*al*F)*(lap(A)-2*al*d(F,A)-d(L,A))/N-k*s*sp.exp(-beta*F)
    sub=lambda e:sp.expand(e.doit()).subs({sp.diff(L,r,2):L2,sp.diff(F,r,2):F2})
    sol=sp.solve([sub(eqN),sub(eqF)],[L2,F2],dict=True)[0]
    return sp.simplify(sub(eqA).subs(sol)*k*sp.exp((2*al-beta)*F))
g2=d(L,L)
print('uncoupled:',sp.simplify(chk(0)*1+ (s*(k**2*sp.exp(2*al*F)-1)-(3-g2*(1-sp.exp(-2*al*F)/k**2)-2*al*d(F,L)))))
S=L+al*F
print('coupled  :',sp.simplify(chk(al)+(s*(k**2-1-al**2)-(3-(1-(1+al**2)/k**2)*d(S,S)))))
# RN star with q<m, Lambda=0: stable; dyonic with q=m: stable
import mpmath as mp
def rn(M,Q,Pm,q,m,lab):
    N=lambda x:mp.sqrt(1-2*M/x+(Q*Q+Pm*Pm)/x**2); U=lambda x:m*N(x)+q*Q/x
    g=lambda x:m*(M-(Q*Q+Pm*Pm)/x)-q*Q*N(x);h=[mp.mpf(j)/200 for j in range(201,4000)];h=[x for x in h if 1-2*M/x+(Q*Q+Pm*Pm)/x**2>0];x0=next(mp.findroot(g,(a,b),solver="anderson") for a,b in zip(h,h[1:]) if g(a)*g(b)<0); lapU=N(x0)**2*mp.diff(U,x0,2)+ (0)
    g2=(N(x0)*mp.diff(lambda x:mp.log(N(x)),x0))**2
    print(lab,'r_eq',mp.nstr(x0,8),'radial curvature sum/mN',mp.nstr(lapU/(m*N(x0)),10),'formula',mp.nstr(-(1-m**2/mp.mpf(q)**2)*g2+Pm**2/x0**4,10),' min star radius (shell, positive bare mass) (Q^2+P^2)/(2M)=',(Q*Q+Pm*Pm)/(2*M))
rn(1.,1.2,0.,.5,1.,'RN star Q=1.2M, q=0.5m:'); rn(1.,.3,1.1,1.,1.,'dyonic star Q=.3,P=1.1, q=m:'); rn(1.,.9,0.,1.3,1.,'RN hole Q=.9M, q=1.3m:')
